from datetime import datetime
import re
import os

date = datetime.now().strftime('%Y%m%d.%H%M%S')
scripts_dir = ""
keepfiles = False

rule finalize:
  input:
    assembly = "assembly.fasta",
    buscos = "busco_short_summary.txt",
    stats = "assembly.stats.txt",
    merqs= "assembly.qv",
    pretext = "assembly.pretext"
  output:
    output = "stats.txt",
  params:
    scripts_dir = "../scripts/",
    rmcmd = "",
  conda:
    '../envs/ass_base.yaml'
  threads: 1
  shell:
    "{params.scripts_dir}get_final_tbl_mult.py -s {input.stats} -b {input.buscos} -m {input.merqs} > {output.output};"
    "{params.rmcmd}"
    "echo 'Pipeline completed';"

# rule get_report:
#   input:
#     stats = "stats,txt",
#     config = "assembly_pipeline.config"
#   output:
#     report = "{base}.report.zip"
#   conda:
#     '../envs/ass_base.yaml'
#   threads: 1
#   shell:
#     "snakemake --snakefile /software/assembly/pipelines/Assembly_pipeline/v2.0/assembly_pipeline/bin/assembly_pipeline.smk --configfile {input.config} --report {output.report};"

rule get_stats:
  input:
    assembly = "assembly.fasta"
  output:
    nseries =  "assembly.nseries.txt",
    stats = "assembly.stats.txt",
    gaps = "assembly.gaps.txt"
  params:
    outbase = "assembly",
    scripts_dir = scripts_dir
  log:
    "logs/" + str(date) + ".j%j.assembly_stats.out",
    "logs/" + str(date) + ".j%j.assembly_stats.err"
  benchmark:
    "logs/" + str(date) + ".assembly_stats.benchmark.txt"
  conda:
    "../envs/ass_base.yaml"
  threads: 1
  shell:
    "{params.scripts_dir}fastalength {input.assembly} | {params.scripts_dir}Nseries.pl > {output.nseries};"
    "{params.scripts_dir}fasta-stats.py -f {input.assembly} -s {output.stats} -r {output.gaps};"
    "sleep 4m"

rule get_stats_gfa:
  input:
    #assembly_fa = "assembly.fa",
    assembly_gfa = "assembly.gfa"
  output:
   # nseries =  "assembly.nseries.txt",
    stats = "assembly.stats.txt",
  params:
    outbase = "assembly",
    scripts_dir = scripts_dir,
    params = " --discover-paths "
  log:
    "logs/" + str(date) + ".j%j.assembly_stats.out",
    "logs/" + str(date) + ".j%j.assembly_stats.err"
  benchmark:
    "logs/" + str(date) + ".assembly_stats.benchmark.txt"
  conda:
    '../envs/gfastastats1.3.10.yaml'
  threads: 1
  shell:
    #"{params.scripts_dir}fastalength {input.assembly_fa} | {params.scripts_dir}Nseries.pl > {output.nseries};"
    "gfastats {params.params} --nstar-report {input.assembly_gfa} > {output.stats};"
    "sleep 4m"

rule run_merqury:
  input:
    meryl_db = os.getcwd() + "/database.meryl",
    assembly = [os.getcwd() + "/assembly.fasta"]
  output:
    completeness = os.getcwd() + "/merqury_run/assembly.completeness.stats",
    qv= os.getcwd() + "/merqury_run/assembly.qv",
    hist = os.getcwd() + "/merqury_run/assembly.assembly.spectra-cn.hist",
    false_dups = os.getcwd() + "/merqury_run/assembly.false_duplications.txt",
    plots = [os.getcwd() + "/merqury_run/assembly.spectra-cn.ln.png", os.getcwd() + "/merqury_run/assembly.spectra-cn.fl.png", os.getcwd() + "/merqury_run/assembly.spectra-cn.st.png"]
  params:
    out_pref = "assembly",
    directory = os.getcwd() + "/merqury_run",
    additional_plot_opts = " "
  log:
    "logs/" + date + ".merqury.out",
    "logs/" + date + ".merqury.err",
  conda:
    "../envs/merqury1.4.1.yaml"
  threads: 4
  shell:
    "mkdir -p {params.directory}; cd {params.directory};"
    "merqury.sh {input.meryl_db} {input.assembly} {params.out_pref};"
    "if [ ! -f {output.hist} ]; then ln -s *{params.out_pref}.spectra-cn.hist {output.hist}; ln -s *{params.out_pref}.spectra-cn.ln.png {output.plots[0]}; ln -s *{params.out_pref}.spectra-cn.fl.png {output.plots[1]};  ln -s *{params.out_pref}.spectra-cn.st.png {output.plots[2]};  fi;"
    "$CONDA_PREFIX/share/merqury/eval/false_duplications.sh {output.hist} > {output.false_dups};"
    "for i in {input.assembly}; do b=`basename $i \".fa\"`;$CONDA_PREFIX/share/merqury/eval/false_duplications.sh {params.directory}/{params.out_pref}.$b.spectra-cn.hist > {params.directory}/$b.false_duplications.txt; done"

rule run_busco:
  input:
    assembly = os.getcwd() + "/assembly.fasta",
    lineage = "/scratch/groups/assembly/shared/databases/busco_v5/busco_v5_lineages/lineages/vertebrata_odb10"
  output:
    summary = os.getcwd() + "/busco/short_summary.txt",
    full = os.getcwd() + "/busco/full_table.tsv",
  params:
    out_path = os.getcwd() + "/busco",
    odb = "vertebrata_odb10",
    buscobase = "assembly",
    rmcmd = "echo 'Removing BUSCO run dir: busco'; \
            rm -r busco;" if keepfiles == True else "" 
  conda:
    '../envs/busco6.0.0.yaml'
  threads: 8
  shell:
    "cd {params.out_path};" 
    "busco -i {input.assembly} -c {threads} -m genome --offline -o {params.buscobase} --out_path {params.out_path} -l {input.lineage};"
    "mv {params.out_path}{params.buscobase}/run_{params.odb}/short_summary.txt {output.summary};"
    "mv {params.out_path}{params.buscobase}/run_{params.odb}/full_table.tsv {output.full};"
    "{params.rmcmd}"
  
rule align_lr:
  input:
    genome = os.getcwd() + "/assembly.fasta",
    reads = os.getcwd() + "/reads.ont.fastq.gz"
  output:
    mapping = "minimap2.bam"
  params:
    align_opts = "ax",
    type = "map-ont",
    split = "",
    compress_cmd = lambda wildcards: "samtools view -Sb - | " \
                   "samtools sort -@ " + str(config["Parameters"]["minimap2_cores"]) +" -o " + wildcards.directory + "/mappings/" + wildcards.name + "_" + wildcards.ext +";" +\
                   "samtools index -c " + wildcards.directory + "/mappings/" + wildcards.name + "_" + wildcards.ext 
  conda:
    "../envs/minimap2.24.yaml"
  threads: 4
  shell:
    "minimap2 -{params.align_opts} {params.type} {params.split} -t {threads} {input.genome} {input.reads} | {params.compress_cmd};"

rule align_illumina:
  input:
    genome = os.getcwd() + "/assembly.fasta",
    reads = [os.getcwd() + "/reads.illumina.1.fastq.gz", os.getcwd() + "/reads.illumina.2.fastq.gz"]
  output:
    mapping = "illumina.bam",
    stats = "illumina.stats.txt"
  params:
    options = ""
  conda:
    "../envs/bwa-mem2.2.1.yaml"
  threads: 4
  shell:
    "bwa-mem2 index {input.genome};"
    "bwa-mem2 mem -Y {params.options} -t {threads} {input.genome} {input.reads} | samtools view -Sb - | samtools sort -@ {threads} -o {output.mapping} -;"
    "samtools index -c {output.mapping};"
    "samtools stats -@ {threads} {output.mapping} > {output.stats};"

rule align_hic:
  input:
    ass = "assembly.fa",
    bwt = "assembly.fa.bwt.2bit.64",
    read1 = "HiC.R1.fastq.gz",
    read2 = "HiC.R2.fastq.gz"
  output:
    mapped = "full_hic.bam",
    unmapped = "unmapped_hic.bam" 
  params:
    outd = "mappings",
    name = "assembly",
    options = "-5SP -T0"
  conda:
    "../envs/bwa-mem2.2.1.yaml"
  shell:
    """
    mkdir -p {params.outd};
    #samtools does not require more than 1 thread
    bwa-mem2 mem {params.options} -t {threads} {input.ass} {input.read1} {input.read2} | samtools view -bS -@ 1 - | \
    tee {output.mapped} | samtools view -@ 1 -b -f 4 \
    > {output.unmapped}
    """

rule align_hic_chromap:
  input:
    ass = "assembly.fa",
    read1 = "HiC.R1.fastq.gz",
    read2 = "HiC.R2.fastq.gz"
  output:
    mapped = "mapped.CM.mq0.bam",
  params:
    outd = "mappings",
    name = "assembly",
    options = "-k 21 -w 30",
    mem = "4G",
    tmpd = "tmp",
  conda:
    "../envs/chromap_samtools.yaml"
  shell:
    """
    threads_half=$(({threads}/2));
    mkdir -p {params.outd};
    mkdir -p {params.tmpd};
    chromap -i  -r {input.ass}  -o {params.outd}/{params.name}.index {params.options};
    chromap --preset hic -x {params.outd}{params.name}.index  -r {input.ass} -1 {input.read1} -2 {input.read2} -t {threads} -q 0 --remove-pcr-duplicates --SAM -o {params.tmpd}/{params.name}.full_hic.sam;
    samtools view -@ $threads_half -b -F 4 {params.tmpd}/{params.name}.full_hic.sam -o {output.mapped};
    rm {params.tmpd}/{params.name}.full_hic.sam;
    rm -r {params.tmpd};
    """

rule filter_chromap:
  input:
    bam = "mapped.CM.mq0.bam"
  output: 
    filtered = "mapped.CM.mq10.bam"
  params:
    mq = 10,
    mem = '4G'
  conda:
    "../envs/chromap_samtools.yaml"
  shell:
    """
    threads_half=$(({threads}/2));
    samtools view -@ $threads_half -b -F 4 -q {params.mq} {input.bam} -o {output.filtered};
    """

rule pairtools_processing:
  input: 
    mapped = "full_hic.bam",
    alength = "assembly.genome"
  output:
    stats = "stats.mq40.txt",
    mappedptsort = "mapped.PT.mq40.name_sorted.bam",
    mappedpt = "mapped.PT.mq40.bam"
  params:
    scripts_dir = "../scripts/",
    mq = 40,
    outd = "pairtools_out",
    tmpd = "tmp",
    name = 'assembly',
    rmcmd = "rm -r {params.tmpd};"
  conda:
    "../envs/dovetail_tools_v2_R.yaml"
  shell:
    """
    export PATH="{params.scripts_dir}:$PATH";
    mkdir -p {params.tmpd};
    mkdir -p {params.outd};

    samtools view -h -@ {threads} {input.mapped} | \
    pairtools parse --min-mapq {params.mq} --walks-policy 5unique --max-inter-align-gap 30 --nproc-in {threads} --nproc-out {threads} \
    --chroms-path {input.alength} -o {params.tmpd}/full_hic.{params.mq}.{params.name}.pairsam.gz;

    pairtools sort --tmpdir={params.tmpd} --nproc {threads} \
    -o {params.tmpd}/full_hic.{params.mq}.{params.name}.sorted.pairsam.gz {params.tmpd}/full_hic.{params.mq}.{params.name}.pairsam.gz

    pairtools dedup --nproc-in {threads} --nproc-out {threads} --mark-dups \
    --output-stats {output.stats} \
    --output {params.outd}/full_hic.{params.mq}.{params.name}.pairsam.dedupped.gz {params.tmpd}/full_hic.{params.mq}.{params.name}.sorted.pairsam.gz

    pairtools split --nproc-in {threads} --nproc-out {threads} {params.outd}/full_hic.{params.mq}.{params.name}.pairsam.dedupped.gz \
    --output-pairs {params.outd}/mapped.mq{params.mq}.{params.name}.pairs \
    --output-sam {params.tmpd}/mapped.PT.mq{params.mq}.{params.name}.sam 
    
    samtools view -bS -@ {threads} {params.tmpd}/mapped.PT.mq{params.mq}.{params.name}.sam | samtools sort -@ {threads} \
    -o {output.mappedpt}; 

    samtools index -c -@ {threads} {output.mappedpt};

    samtools sort -n -@ {threads} {output.mappedpt} -o {output.mappedptsort}

    echo pairtools done, now running {params.rmcmd}
    {params.rmcmd}
    """

rule pairtools_processing_parse:
  input: 
    mapped = "full_hic.bam",
    alength = "assembly.genome"
  output:
    psamo = "mq.pairsam.gz",
  params:
    scripts_dir = "../scripts/", 
    mq = 40,
    outd = "pairtools_out",
    tmpd = "tmp",
    name = 'assembly',
  conda:
    "../envs/dovetail_tools_v2_R.yaml"
  shell:
    """
    export PATH="{params.scripts_dir}:$PATH";
    mkdir -p {params.tmpd};
    mkdir -p {params.outd};
    threads_half=$(({threads}/2));
    samtools view -h -@ 1 {input.mapped} | \
    pairtools parse --min-mapq {params.mq} --walks-policy 5unique --max-inter-align-gap 30 --nproc-in $threads_half --nproc-out $threads_half \
    --chroms-path {input.alength} -o {output.psamo};

    """

rule pairtools_processing_sort:
  input: 
    psamo = "mq.pairsam.gz"
  output:
    spsamo = "mq.sorted.pairsam.gz"
  params:
    scripts_dir = "../scripts/", 
    mq = 40,
    outd = "pairtools_out",
    tmpd = "tmp",  
    name = 'assembly',
  conda:
    "../envs/dovetail_tools_v2_R.yaml"
  shell:
    """
    export PATH="{params.scripts_dir}:$PATH";

    pairtools sort --tmpdir={params.tmpd} --nproc {threads} \
    -o {output.spsamo} {input.psamo}
    """

rule pairtools_processing_dedup:
  input: 
    spsamo = "mq.sorted.pairsam.gz"
  output:
    spsamdedup = "mq.pairsam.dedupped.gz",
    stats = "stats.mq40.txt",
  params:
    scripts_dir = "../scripts/", 
    mq = 40,
    outd = "pairtools_out",
    tmpd = "tmp", 
    name = 'assembly',
  conda:
    "../envs/dovetail_tools_v2_R.yaml"
  shell:
    """
    export PATH="{params.scripts_dir}:$PATH";
    threads_half=$(({threads}/2));
    pairtools dedup --nproc-in $threads_half --nproc-out $threads_half --mark-dups \
    --output-stats {output.stats} \
    --output {output.spsamdedup} {input.spsamo}
 
    """

rule pairtools_processing_split:
  input: 
    spsamdedup = "mq.pairsam.dedupped.gz"
  output:
    mappedptsort = "mapped.PT.mq40.name_sorted.bam",
    mappedpt = "mapped.PT.mq40.bam"
  params:
    scripts_dir = "../scripts/", 
    mq = 40,
    outd = "pairtools_out",
    tmpd = "tmp",   
    name = 'assembly',
    sortmem = "10G",  # samtools sort memory PER THREAD: threads x sortmem must fit in the job memory
  conda:
    "../envs/dovetail_tools_v2_R.yaml"
  shell:
    """
    export PATH="{params.scripts_dir}:$PATH";
    threads_half=$(({threads}/2));
    cd {params.outd};
    pairtools split --nproc-in $threads_half --nproc-out $threads_half {input.spsamdedup} \
    --output-pairs {params.outd}/mapped.mq{params.mq}.{params.name}.pairs \
    --output-sam {params.tmpd}/mapped.PT.mq{params.mq}.{params.name}.sam 
    
    cis_pairs_dist.v03.R {params.outd}/mapped.mq{params.mq}.{params.name}.pairs ../{params.name}.mq{params.mq}
   
    samtools view -bS {params.tmpd}/mapped.PT.mq{params.mq}.{params.name}.sam > {params.tmpd}/tmp.mapped.PT.mq{params.mq}.{params.name}.bam 
   
    samtools sort -@ {threads} -m {params.sortmem} {params.tmpd}/tmp.mapped.PT.mq{params.mq}.{params.name}.bam -o {output.mappedpt}; 

    samtools index -c -@ {threads} {output.mappedpt};

    samtools sort -n -@ {threads} -m {params.sortmem} {output.mappedpt} -o {output.mappedptsort}
    
    echo pairtools done, now running {params.rmcmd}
    {params.rmcmd}

    """

rule qc_statistics:
  input:
    statmq = "stats.mq40.txt",
    mapbam = "mapped.PT.mq40.bam",
  output:
    libstats = "HiC_QC_LibraryStats_mq40.txt",
  params:
    scripts_dir = "../scripts/",
    assemblylength = "",
    deepseq = False,
    outd = "pairtools_out",
    pslibstats = "HiC_QC_LibraryStats_extrapolated_mq40.txt",
    add_preseq_opts = ""
  conda:
    "../envs/dovetail_tools_v2_R.yaml"
  shell:
    """
    export PATH="{params.scripts_dir}:$PATH"; 
    # QC Library statistics
    get_qc.py -p {input.statmq} > {output.libstats};
    sleep 5m
  # preseq extrapolation and QC Library statistics
  # preseq is not allowed to fail the job: it can exit 0 without writing its output
  # ("too many defects in the approximation"), so check the file, retry once in
  # defects mode (-D), and let get_qc_preseq_cnag.py check the curve and report NA if
  # there is still no usable estimate. The mode (-m) says how the estimate was obtained.
  # The assembly name is in the preseq file name so that QC of several assemblies
  # in the same directory don't overwrite each other's results.
    if [ {params.deepseq} == "False" ]; then
    preseq_out={params.outd}/mapped.PT.mq{wildcards.mq}.{wildcards.name}.preseq
    rm -f $preseq_out
    preseq_mode=default
    if [[ " {params.add_preseq_opts} " == *" -D "* || " {params.add_preseq_opts} " == *" -defects "* ]]; then
      preseq_mode=defects
    fi
    preseq lc_extrap -B -P -e 2.1e9 -s 1e8 {params.add_preseq_opts}  -seg_len {params.assemblylength} \
    -o $preseq_out {input.mapbam} || true
    if [ ! -s $preseq_out ] && [ $preseq_mode == "default" ]; then
      echo "WARNING: preseq lc_extrap produced no output; retrying in defects mode (-D)" >&2
      preseq_mode=defects_retry
      preseq lc_extrap -B -P -D -e 2.1e9 -s 1e8 {params.add_preseq_opts}  -seg_len {params.assemblylength} \
      -o $preseq_out {input.mapbam} || true
    fi
    get_qc_preseq_cnag.py -p {input.statmq} -d $preseq_out -m $preseq_mode > {params.pslibstats};
    fi
    """

rule read_screening:
  input:
    umapped = "unmapped_hic.bam",
  output:
    ufasta = "unmapped_hic.fasta",
    subufasta = "unmapped_hic.100_reads.fasta",
    blastoutbscore = "100_unmapped_reads_vs_nt_25cul1_1e25.megablast.sorted_by_bitscore.out",
    blastoutbscorethits = "100_unmapped_reads_vs_nt_25cul1_1e25.megablast.sorted_by_bitscore.tophits",
    blastoutorganisms = "100_unmapped_reads_vs_nt_25cul1_1e25.megablast.organisms.txt"
  params:
    scripts_dir = "../scripts/",
    outd = "out/blast/",
    readforblast = "",
    blastdb = "/scratch_isilon/groups/assembly/data/blastdbs",
  conda:
    "../envs/blast_samtools.yaml"
  shell:
    """
    export PATH="{params.scripts_dir}:$PATH" 
    export BLASTDB={params.blastdb};
    mkdir -p {params.outd};

    samtools view {input.umapped} | gawk '{{print $1"\t"$10}}' | TblToFasta > {output.ufasta};
    
    FastaToTbl {output.ufasta} | gawk 'NR <= {params.readforblast} {{ print }}' - | TblToFasta > {output.subufasta};
    
    blastn -task megablast -query {output.subufasta} -db nt -outfmt '6 qseqid staxids bitscore std sscinames sskingdoms stitle' \
    -max_target_seqs 25 -culling_limit 2 -num_threads {threads} -evalue 1e-25 | sort -k 3rn > {output.blastoutbscore};

    cut -f 3,5-6,11,14,17 {output.blastoutbscore} | head -n 5  > {output.blastoutbscorethits}

    cut -f 17-20 {output.blastoutbscore} | perl -ne '@data=split/\\s+/,$_; print "$data[0] $data[1]\\n";' | sort -k1,1  | uniq > {output.blastoutorganisms};

    """

rule get_extension_gaps:
  input:
    sla = "assembly.fa" ,
  output:
    gaps_bed = "gaps.bed",
    gaps = "gaps.bg"
  params:
    scripts_dir = "../scripts/"
  conda:
    '../envs/gfastastats1.3.10.yaml'
  shell:
    """
    gfastats -b gaps {input.sla} > {output.gaps_bed};
    cat {output.gaps_bed}| {params.scripts_dir}/gap_bed2bedgraph.sh > {output.gaps} ;
    sleep 4m
    """

# Read depth: primary and supplementary alignments, not secondary (0x100). bedtools genomecov
# counts secondary ones too, so repeats showed ~1000x where the reads gave ~100x.
rule get_extension_cov:
  input:
    sbam = "sorted.bam"
  output:
    ontcov = "ONTcoverage.bg"  
  conda:
    "../envs/merqury1.3.yaml"
  shell:
    """
    samtools view -u -F 0x100 {input.sbam} | bedtools genomecov -bga -ibam stdin > {output.ontcov}
    """

rule tidk_search:
  input:
    sla = "assembly.fa" 
  output:
    tel = "TTAGGG_telo.bg"
  params:
    outd = "out",
    teloseq = "TTAGGG",
    outname = "TTAGGG"
  conda:
    "../envs/tidk-0.2.65.yaml"
  shell:
    """
    cd {params.outd}

    tidk search -s {params.teloseq} -o {params.outname}  -e bedgraph --dir $PWD {input.sla}
    
    ln -s {params.outname}_telomeric_repeat_windows.bedgraph {output.tel}
    
    sleep 5m
    """

rule red_mask:
  input:
    sla = "assembly.fa"
  output:
    msk = "assembly.softmasked.fa",
    rpt = "assembly.rpt",
    bg = "assembly.repeats.bg"
  params:
    scripts_dir = "../scripts/",
    outd = "repeats",
    name = "assembly",
    window = 10000,
  conda:
    "../envs/red-threads2.1.0.yaml"
  threads: 16
  shell:
    """
    export PATH="{params.scripts_dir}:$PATH"
    mkdir -p {params.outd}/red_in.{params.name}
    # Red names its outputs after the input file: link it as <name>.fa
    ln -sf $(readlink -f {input.sla}) {params.outd}/red_in.{params.name}/{params.name}.fa
    Red -gnm {params.outd}/red_in.{params.name}/{params.name}.fa -msk {params.outd} -rpt {params.outd} -frm 1 -hrd 0 -ksm 1 -cor {threads}
    mv {params.outd}/{params.name}.msk {output.msk}
    rm -r {params.outd}/red_in.{params.name}
    red_rpt2bg.py -r {output.rpt} -f {output.msk} -w {params.window} -o {output.bg}

    sleep 5m
    """

rule telo_scan:
  input:
    sla = "assembly.fa"
  output:
    tel3 = "TTAGGG.3p_telomere.bg",
    tel5 = "TTAGGG.5p_telomere.bg",
  params:
    scripts_dir = "../scripts/",
    outd = "out",
    teloseq = "TTAGGG",
    outname = "assembly",
    opts = "--repeat-bands"
  conda:
    "../envs/telo_scan.yaml"
  shell:
    """
    export PATH="{params.scripts_dir}:$PATH"
    # local TMPDIR avoids a harmless multiprocessing cleanup error on network scratch
    export TMPDIR=${{TMPDIR_LOCAL:-/tmp}}
    INPUT=$(readlink -f {input.sla})
    mkdir -p {params.outd}
    cd {params.outd}

    python -c "import matplotlib" || {{ echo "telo_scan: matplotlib missing, karyograms would not be drawn" >&2; exit 1; }}

    telo_scan.py -i $INPUT -m {params.teloseq} -o {params.outname} --threads {threads} {params.opts}

    if [[ -s {params.outname}.classification.tsv && ! -s {params.outname}.karyogram.strict.png ]]; then
      echo "telo_scan: classification written but no karyogram" >&2; exit 1
    fi

    sleep 5m
    """

rule tidk_explore:
  input:
    sla = "assembly.fa" 
  output:
    tel = "telomeres.bg"
  params:
  conda:
    "../envs/tidk-0.2.65.yaml"
  shell:
    """
    cd {params.outd}

    tidk explore -x 12 -m 5 {input.sla} > out.tidk_explore.txt
    """

rule get_extension_telomeres:
  input:
    sla = "assembly.fa" 
  output:
    tel = "telomeres.bg"
  params:
    outd = "out"
  conda:
    "../envs/tidk-0.2.0.yaml"
  shell:
    """
    #explore the telomeric repeats on the genome for motifs 5-12 long
      
    #fixed this line had tidk explore twice
    
    cd {params.outd}

    tidk explore -x 12 -m 5 --output out --dir telomeres --extension bedgraph --fasta {input.sla} \
    &> telomeric_explore.log

    #format to a proper bedgraph for pretext
    egrep -v ^id telomeres/out_telomeric_locations.bedgraph | cut -f 1-4 > {output.tel}
    sleep 3m
    """

rule generate_diploid:
  input: 
    hap1 = "assembly.hap1.fa",
    hap2 = "assembly.hap2.fa"
  output:
    diploid = "assembly.diploid.fa"
  shell:
    """
    cat {input.hap1} | sed 's/>/>H1_/' > {output.diploid}
    cat {input.hap2} | sed 's/>/>H2_/' >> {output.diploid}
    sleep 5m
    """
    