import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import yaml


REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / 'deploy.py'
TEMPLATES = 'include/reference_config_templates'
CONFIGS = {
    'rnaseq': 'workflows/rnaseq/config/config.yaml',
    'chipseq': 'workflows/chipseq/config/config.yaml',
    'downstream': 'workflows/rnaseq/downstream/config.yaml',
}


class UniqueKeyLoader(yaml.SafeLoader):
    """By default PyYAML silently uses the last of any duplicate keys."""

    def construct_mapping(self, node, deep=False):
        keys = [self.construct_object(k, deep=True) for k, _ in node.value]
        if len(keys) != len(set(keys)):
            raise ValueError(f'duplicate keys: {keys}')
        return super().construct_mapping(node, deep)


def load_yaml(path):
    return yaml.load(path.read_text(), Loader=UniqueKeyLoader)


class DeploymentTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.source = self.root / 'source'
        self.project = self.root / 'project'
        self.source.mkdir()
        self.env = dict(os.environ, GIT_CONFIG_GLOBAL=os.devnull,
                        GIT_AUTHOR_NAME='Test', GIT_AUTHOR_EMAIL='test@example.org',
                        GIT_COMMITTER_NAME='Test', GIT_COMMITTER_EMAIL='test@example.org')
        self.env.pop('LCDBWF_ADDITIONAL_MAIN', None)
        self.git(self.source, 'init', '-b', 'master')
        shutil.copy(SCRIPT, self.source)
        (self.source / 'env.yml').write_text('original\n')
        (self.source / 'env-r.yml').write_text('R environment\n')
        (self.source / '.gitignore').write_text('data/\n')
        (self.source / 'docs').mkdir()
        (self.source / 'docs/with space').write_text('original docs\n')
        for name in (
            'include/template.yaml', 'lib/helpers.py', 'lib/__pycache__/cached.pyc',
            'scripts/rnaseq/run.sh', 'scripts/chipseq/analyze.py',
            'workflows/rnaseq/Snakefile', 'workflows/rnaseq/config/main.yaml',
            'workflows/rnaseq/rnaseq_trackhub.py', 'workflows/rnaseq/run_test.sh',
            'workflows/rnaseq/downstream/report.Rmd', 'workflows/rnaseq/downstream/text.yaml',
            'workflows/rnaseq/downstream/unrelated.txt',
            'workflows/chipseq/Snakefile', 'workflows/chipseq/config/main.yaml',
            'workflows/chipseq/chipseq_trackhub.py', 'workflows/figures/plot.R',
        ):
            file = self.source / name
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_text(name)
        (self.source / 'include/alias.yaml').symlink_to('template.yaml')
        (self.source / 'scripts/rnaseq/run.sh').chmod(0o755)
        self.base = self.commit(self.source)

    def git(self, cwd, *args):
        return subprocess.check_output(
            ['git', *args], cwd=cwd, env=self.env, universal_newlines=True
        ).strip()

    def commit(self, cwd):
        self.git(cwd, 'add', '-A')
        self.git(cwd, 'commit', '-qm', 'test change')
        return self.git(cwd, 'rev-parse', 'HEAD')

    def deploy(self, *args, success=True):
        result = subprocess.run([sys.executable, str(SCRIPT), '--dest', str(self.project), *args],
                                cwd=self.root, env=self.env, universal_newlines=True,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        self.assertEqual(result.returncode == 0, success, result.stderr)
        return result.stderr

    def add_configs(self):
        """Commit this repository's actual templates and configs to the source."""
        for name in CONFIGS.values():
            shutil.copy(REPO / name, self.source / name)
        # Only the files that could be deployed, not e.g. .DS_Store
        shutil.copytree(REPO / TEMPLATES, self.source / TEMPLATES, symlinks=True,
                        ignore=shutil.ignore_patterns('.*'))
        self.commit(self.source)

    def assert_configured(self, flavor, organism, template):
        expected = load_yaml(REPO / TEMPLATES / template)
        self.assertEqual(expected['organism'], organism)
        for workflow in ('rnaseq', 'chipseq'):
            config = self.project / CONFIGS[workflow]
            self.assertEqual(config.exists(), flavor in (workflow, 'full'))
            if config.exists():
                original = REPO / CONFIGS[workflow]
                self.assertTrue(config.read_text().startswith(original.read_text().rstrip()))
                self.assertEqual(load_yaml(config), {**load_yaml(original), **expected})
        downstream = self.project / CONFIGS['downstream']
        self.assertEqual(downstream.exists(), flavor != 'chipseq')
        if downstream.exists():
            original = load_yaml(REPO / CONFIGS['downstream'])
            self.assertEqual(load_yaml(downstream), {**original, 'genus_species': organism})
        record = json.loads((self.project / '.lcdb-wf-deployment.json').read_text())
        self.assertEqual(record['organism'], organism)
        self.assertEqual(record['reference'], f'{TEMPLATES}/{template}')

    def test_organism_by_flavor(self):
        self.add_configs()
        for flavor in ('rnaseq', 'chipseq', 'full'):
            with self.subTest(flavor=flavor):
                self.project = self.root / flavor
                # file:// also checks that templates are found in a bare clone
                self.deploy('--repo', self.source.as_uri(), '--flavor', flavor,
                            '--organism', 'Danio rerio')
                self.assert_configured(flavor, 'Danio rerio', 'Danio_rerio/GRCz11.yaml')

    def test_all_templates(self):
        self.add_configs()
        templates = sorted((self.source / TEMPLATES).glob('*/*.yaml'))
        self.assertTrue(templates)
        for i, template in enumerate(templates):
            organism = template.parent.name.replace('_', ' ')
            with self.subTest(template=template):
                self.project = self.root / f'template{i}'
                self.deploy('--repo', str(self.source), '--organism', organism,
                            '--reference', template.stem)
                self.assert_configured('full', organism,
                                       template.relative_to(self.source / TEMPLATES))

    def test_organism_matching(self):
        self.add_configs()
        for i, (args, organism, template) in enumerate((
            (['mus_musculus', '--reference', 'gencode_m25'],
             'Mus musculus', 'Mus_musculus/GENCODE_M25.yaml'),
            # The alias isn't a separate choice, so --reference isn't needed
            (['saccharomyces  cerevisiae'],
             'Saccharomyces cerevisiae', 'Saccharomyces_cerevisiae/S288C.yaml'),
        )):
            with self.subTest(args=args):
                self.project = self.root / f'match{i}'
                self.deploy('--repo', str(self.source), '--organism', *args)
                self.assert_configured('full', organism, template)

    def test_invalid_organism_or_reference(self):
        self.add_configs()
        for args, message in (
            (['--organism', 'Homo sapien'], 'Available: Danio rerio'),
            (['--organism', ''], 'No reference config template'),
            (['--organism', 'Homo sapiens'], 'Available: GENCODE, GENCODE_v19, GRCh37, hg19'),
            (['--organism', 'Homo sapiens', '--reference', 'hg18'], "No reference 'hg18'"),
            (['--reference', 'GENCODE'], '--reference requires --organism'),
        ):
            with self.subTest(args=args):
                log = self.deploy('--repo', str(self.source), *args, success=False)
                self.assertIn(message, log)
                self.assertFalse(self.project.exists())

    def test_no_organism_leaves_configs_unedited(self):
        self.add_configs()
        self.deploy('--repo', str(self.source))
        for name in CONFIGS.values():
            self.assertEqual((self.project / name).read_bytes(), (REPO / name).read_bytes())
        record = json.loads((self.project / '.lcdb-wf-deployment.json').read_text())
        self.assertIsNone(record['organism'])
        self.assertIsNone(record['reference'])

    def test_local_export_uses_committed_files(self):
        (self.source / 'env.yml').write_text('uncommitted')
        (self.source / 'include/untracked').touch()
        log = self.deploy('--repo', str(self.source), '--flavor', 'rnaseq')
        self.assertIn('uncommitted changes', log)
        self.assertNotIn('git archive', log)
        self.assertNotIn('\x1b', log)
        self.assertFalse((self.project / 'lib/__pycache__').exists())
        p = self.project
        self.assertFalse((p / '.git').exists())
        self.assertFalse((p / 'docs').exists())
        self.assertEqual((p / 'env.yml').read_text(), 'original\n')
        record = json.loads((p / '.lcdb-wf-deployment.json').read_text())
        self.assertEqual(record['git']['commit'], self.base)
        self.assertEqual(record['git']['repo'], str(self.source.resolve()))
        self.assertEqual(record['flavor'], 'rnaseq')
        self.assertEqual((p / '.lcdb-wf-deployment.json').stat().st_mode & 0o777, 0o440)
        self.assertFalse((p / 'include/untracked').exists())
        self.assertTrue((p / 'include/alias.yaml').is_symlink())
        self.assertTrue(os.access(p / 'scripts/rnaseq/run.sh', os.X_OK))
        self.assertFalse((p / 'scripts/chipseq').exists())
        self.assertEqual([d.name for d in (p / 'workflows').iterdir()], ['rnaseq'])
        self.assertFalse((p / 'workflows/rnaseq/run_test.sh').exists())
        self.assertEqual({f.name for f in (p / 'workflows/rnaseq/downstream').iterdir()},
                         {'report.Rmd', 'text.yaml'})
        self.assertEqual((self.source / 'env.yml').read_text(), 'uncommitted')

    def test_remote_tag_and_full_flavor(self):
        self.git(self.source, 'tag', '-a', 'v1', '-m', 'first release')
        (self.source / 'env.yml').write_text('newer commit')
        self.commit(self.source)
        self.deploy('--repo', self.source.as_uri(), '--branch', 'v1')
        record = json.loads((self.project / '.lcdb-wf-deployment.json').read_text())
        self.assertEqual(record['git']['commit'], self.base)
        self.assertEqual(record['git']['ref'], 'v1')
        self.assertEqual(record['git']['repo'], self.source.as_uri())
        self.assertEqual((self.project / 'env.yml').read_text(), 'original\n')
        self.assertEqual({d.name for d in (self.project / 'workflows').iterdir()},
                         {'rnaseq', 'chipseq', 'figures'})
        self.assertTrue((self.project / 'scripts/rnaseq/run.sh').is_file())
        self.assertTrue((self.project / 'scripts/chipseq/analyze.py').is_file())

    def test_local_branch_does_not_switch_checkout(self):
        self.git(self.source, 'branch', 'old')
        (self.source / 'env.yml').write_text('newer commit')
        tip = self.commit(self.source)
        self.git(self.source, 'tag', 'old')
        log = self.deploy('--repo', str(self.source), '--branch', 'old',
                          '--flavor', 'chipseq', '--verbose')
        self.assertIn('git archive', log)
        self.assertEqual(self.git(self.source, 'rev-parse', 'HEAD'), tip)
        self.assertEqual((self.project / 'env.yml').read_text(), 'original\n')
        self.assertEqual([d.name for d in (self.project / 'workflows').iterdir()], ['chipseq'])
        self.assertTrue((self.project / 'scripts/chipseq/analyze.py').is_file())
        self.assertFalse((self.project / 'scripts/rnaseq').exists())

    def test_invalid_revision_and_script_mismatch_leave_source_intact(self):
        self.deploy('--repo', str(self.source), '--branch', 'missing', success=False)
        self.assertFalse(self.project.exists())
        (self.source / 'deploy.py').write_text('different version')
        tip = self.commit(self.source)
        self.deploy('--repo', str(self.source), success=False)
        self.assertFalse(self.project.exists())
        self.assertEqual(self.git(self.source, 'rev-parse', 'HEAD'), tip)

    def test_additional_packages(self):
        conda = self.root / 'conda'
        conda.write_text(
            '#!/bin/sh\n'
            'if [ "$1" = install ]; then printf "%s\\n" "$@" >> packages; fi\n'
        )
        conda.chmod(0o755)
        self.env['PATH'] = str(self.root) + os.pathsep + self.env['PATH']
        self.env['LCDBWF_ADDITIONAL_MAIN'] = "plugin 'numpy >=2'"
        args = ('--repo', str(self.source), '--build-envs')
        self.deploy(*args, '--additional-main', 'other', success=False)
        self.assertFalse(self.project.exists())
        self.deploy(*args, '--additional-r', 'r-extra')
        self.assertEqual((self.project / 'packages').read_text().splitlines(), [
            'install', '-y', '-p', './env', 'plugin', 'numpy >=2',
            'install', '-y', '-p', './env-r', 'r-extra',
        ])

    def test_existing_project_untouched(self):
        self.project.mkdir()
        config = self.project / 'env.yml'
        config.write_text('experiment\n')
        self.deploy('--repo', str(self.source), success=False)
        self.assertEqual(list(self.project.iterdir()), [config])
        self.assertEqual(config.read_text(), 'experiment\n')
