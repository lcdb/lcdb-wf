import os
import glob
from numbers import Real
from snakemake import shell

log = snakemake.log_fmt_shell()
logfile = None
extra = snakemake.params.get('extra', '')

outdir, basebed = os.path.split(snakemake.output.bed)
label = snakemake.params.block['label']
extra = snakemake.params.block.get('extra', '')

def bam_to_pe_bedgraph(bam):
    fragments_bedgraph = os.path.join(os.path.dirname(snakemake.output.bed), os.path.basename(bam) + ".fragments.bedgraph")
    shell(
        "bamCoverage "
        "--bam {bam} "
        "-o {fragments_bedgraph} "
        "-p {snakemake.threads} "
        "--outFileFormat bedgraph "
        "--skipNonCoveredRegions "  # SEACR expects zeros to be removed from the bedgraph

        # the following match the params used in the bigwig rule
        "--samFlagExclude 1024 "
        "--minMappingQuality 20 "
        "--binSize 1 "
        "--extendReads 300 "
    )
    return fragments_bedgraph

# If no control, make sure a threshold was passed before continuing
if not snakemake.input.control:
    threshold = snakemake.params.block.get('threshold')
    if isinstance(threshold, bool) or not isinstance(threshold, Real) or not 0 < threshold < 1:
        raise ValueError(
            "Control-free SEACR run {!r} requires a numeric 'threshold' "
            "strictly between 0 and 1.".format(label)
        )

ip_bedgraph = bam_to_pe_bedgraph(snakemake.input.ip[0])
control_bedgraph = None
if snakemake.input.control:
    control_bedgraph = bam_to_pe_bedgraph(snakemake.input.control[0])
    background = control_bedgraph
    normalization = 'norm'
else:
    background = threshold
    normalization = 'non'

cmds = "SEACR_1.3.sh {ip_bedgraph} {background} {normalization} relaxed $(dirname {snakemake.output})/peaks"
shell(cmds + ' {log}')
output = os.path.join(os.path.dirname(snakemake.output[0]), "peaks.relaxed.bed")

# Clean up output: remove negative coords, clip to the genome, then sort.
bed6 = os.path.join(outdir, 'peaks.bed6.tmp')
genome_bed = os.path.join(outdir, 'peaks.genome.tmp')
clipped_bed = os.path.join(outdir, 'peaks.clipped.tmp')
shell('''awk '{{OFS="\t"; print $1,$2,$3,".",$4,"."}}' {output:q} > {bed6:q}''')
shell(
    """awk -F "\\t" '{{OFS="\\t"; print $1, "0", $2}}' """
    "{snakemake.input.chromsizes:q} > {genome_bed:q}"
)
shell(
    "export LC_COLLATE=C; "
    """awk -F "\\t" '{{OFS="\\t"; if (($2>0) && ($3>0)) print $0}}' {bed6:q} | """
    "bedtools intersect -a - -b {genome_bed:q} > {clipped_bed:q} "
    "&& bedSort {clipped_bed:q} {snakemake.output.bed:q} "
    "&& rm {bed6:q} {clipped_bed:q} {genome_bed:q}"
)

# TODO: implement the bedgraph creation as a separate rule that runs if any seacr are configured.
# TODO: seacr creates tmp files in the working directory, which clutter the
# main workflow dir. They do appear to be cleaned up afterwards., but it would
# be better to set the working directory to the peak-calling dir so that the
# clutter only happens there.
shell('rm {ip_bedgraph}')
if control_bedgraph is not None:
    shell('rm {control_bedgraph}')
