import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / 'deploy.py'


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
