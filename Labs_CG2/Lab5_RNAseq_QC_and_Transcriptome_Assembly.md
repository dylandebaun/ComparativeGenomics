# Lab 4: RNA-seq QC and Transcriptome Assembly

RNA-seq data is one of the most valuable sources of evidence for annotating a genome, because it shows which parts of the genome are actually transcribed and how exons are spliced together. As we discussed in lecture, pipelines like funannotate can automate genome annotation, and they rely heavily on a good transcriptome.

Today you will build and evaluate that transcriptome: downloading the reads, quality control, trimming, de novo assembly with Trinity, and assessing the assembly with BUSCO.

> **Working with your own RNA-seq data?** Use your own reads instead of ERR15551480, and **do not subsample them**. Skip the download and subsampling steps below, and set `R1` and `R2` in each job file to your own forward and reverse FASTQ files. Because you are using the full dataset, your jobs may need more time and memory than listed here. **Answer every question for your own data**, and note which data and species you used.

## Set up

Create the directories for today's lab:

```bash
cd mendel-nas1/Comparative_Genomics_Course/
mkdir -p annotation/{qc,trimmed,assembly,busco}
cd annotation
```

For the first set of tasks (download, subsampling, FastQC, and trimming), load my `genome-assembly` environment. Include these lines in each of your job files as well:

```bash
source /home/ddebaun/mendel-nas1/miniconda3/bin/activate
conda activate /home/ddebaun/mendel-nas1/miniconda3/envs/genome-assembly
```

## Getting the RNA-seq data

> **Own data:** Skip this section and the subsampling section. Copy or link your RNA-seq FASTQ files into your `annotation` folder instead.

Using the NCBI SRA Toolkit and following what we did in Lab 1, download the RNA-seq data (accession **ERR15551480**).

**Q1. Paste your job file or commands for downloading the data.** (Own data: briefly describe your RNA-seq data, such as the tissue, sequencing platform, and whether it is paired-end, and where the files came from.)

When the download is complete, remove the prefetch folder:

```bash
rm -r ERR15551480
```

## Subsampling

> **Own data:** Do not subsample. Skip this section.

To speed up the analysis, we will keep only 25% of the reads:

```bash
seqtk sample -s 100 ERR15551480_1.fastq 0.25 > ERR15551480_1_0.25.fastq
seqtk sample -s 100 ERR15551480_2.fastq 0.25 > ERR15551480_2_0.25.fastq
```

## RNA-seq quality control

Make a job file that runs FastQC on the reads. Check Lab 2 for resource requirements.

```bash
R1="ERR15551480_1_0.25.fastq"   # own data: your forward reads
R2="ERR15551480_2_0.25.fastq"   # own data: your reverse reads

fastqc $R1 $R2 -o qc/ -t ${SLURM_CPUS_PER_TASK}
```

Download the HTML reports to your computer and inspect them.

**Q2. Did FastQC mark any of the tests as failures? Are these true failures?** (Hint: think about how RNA-seq data differs from genomic DNA data.)

## Read trimming

Next, trim adapters and low-quality bases with Trimmomatic. Put this in a job file:

```bash
R1="ERR15551480_1_0.25.fastq"   # own data: your forward reads
R2="ERR15551480_2_0.25.fastq"   # own data: your reverse reads

trimmomatic PE -Xmx6g -threads ${SLURM_CPUS_PER_TASK} \
    $R1 $R2 \
    trimmed/R1_paired.fq trimmed/R1_unpaired.fq \
    trimmed/R2_paired.fq trimmed/R2_unpaired.fq \
    ILLUMINACLIP:TruSeq3-PE-2.fa:2:30:10:8:true  \
    LEADING:5 TRAILING:5 SLIDINGWINDOW:4:20 MINLEN:50
```

> **Own data:** Make sure the adapter file matches your library prep (check FastQC's "Adapter Content" and "Overrepresented sequences" modules). If your data are single-end, use `trimmomatic SE` with one input and one output file.

**Q3. What percent of reads were kept as pairs?**

Now rerun FastQC on the trimmed paired reads (`trimmed/R1_paired.fq` and `trimmed/R2_paired.fq`).

**Q4. Did anything change after trimming?**

## Transcriptome assembly

Like genomes, transcriptomes can be assembled de novo or with a reference-guided approach. Here we use the de novo approach, which commonly uses the program Trinity.

Trinity runs three programs in sequence: Inchworm, Chrysalis, and Butterfly. Trinity does not work well in the `genome-assembly` environment, so this job loads my separate `trinity_env` environment.

**trinity.sh**

```bash
#!/bin/bash
#SBATCH --job-name=trinity
#SBATCH --nodes=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=40gb
#SBATCH --reservation=ddebaun_37
#SBATCH --time=30:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=[user]@amnh.org
#SBATCH --output=slurm-%x-%j.out

source /home/ddebaun/mendel-nas1/miniconda3/bin/activate
conda activate /home/ddebaun/mendel-nas1/miniconda3/envs/trinity_env

Trinity --full_cleanup \
    --seqType fq \
    --left trimmed/R1_paired.fq \
    --right trimmed/R2_paired.fq \
    --CPU ${SLURM_CPUS_PER_TASK} --max_memory 40G \
    --output assembly/trinity
```

> **Own data:** For single-end reads, replace `--left` and `--right` with `--single trimmed/[your_reads].fq`. A full, unsubsampled dataset can need considerably more memory and time; a common rule of thumb is about 1 GB of RAM per million read pairs. Raise `--mem`, `--max_memory`, and `--time` together if needed.

Trinity takes a long time to run. Start the job and check the log to make sure it doesn't throw an error.

If you are using ERR15551480, then once you've confirmed it is running, copy over my completed assembly:

```bash
cp /home/ddebaun/mendel-nas1/Comparative_Genomics_Course/annotation/assembly/trinity.Trinity.fasta assembly/
```

> **Own data:** The provided assembly is not from your reads, so let your Trinity job run to completion before continuing. Your assembly will be written to `assembly/trinity.Trinity.fasta`.

**Q5. Why might we assemble our transcripts before we align them to the genome?**

## Assessing the transcriptome

### Assembly statistics

Trinity comes with a script that summarizes the assembly. Load the Trinity environment on a compute node and run:

```bash
conda activate /home/ddebaun/mendel-nas1/miniconda3/envs/trinity_env
$CONDA_PREFIX/opt/trinity-*/util/TrinityStats.pl assembly/trinity.Trinity.fasta > assembly/trinity_stats.txt
cat assembly/trinity_stats.txt
```

Trinity names each sequence with a "gene" ID and a "transcript" (isoform) ID, for example `TRINITY_DN100_c0_g1_i1`, where `g1` is the gene and `i1` is the isoform.

**Q6. How many Trinity "genes" and how many transcripts were assembled? What is the contig N50?**

**Q7. Why is N50 less meaningful for a transcriptome than for a genome assembly?**

### BUSCO

As with our genome assemblies, BUSCO tells us how complete the transcriptome is by searching for single-copy orthologs expected in nearly every member of a lineage. This time, run it in **transcriptome mode**. Switch back to the `genome-assembly` environment and make a job file with 24 CPUs and 20 GB of memory:

```bash
source /home/ddebaun/mendel-nas1/miniconda3/bin/activate
conda activate /home/ddebaun/mendel-nas1/miniconda3/envs/genome-assembly

busco -i assembly/trinity.Trinity.fasta \
    -m transcriptome \
    -l lepidoptera_odb10 \
    -c ${SLURM_CPUS_PER_TASK} \
    -o busco_trinity \
    --out_path busco
```

> **Own data:** Choose the most specific BUSCO lineage that fits your species. You can list the options with `busco --list-datasets`. Report which lineage you used.

When it finishes, look at the short summary file in `busco/busco_trinity/`.

**Q8. What percent of BUSCOs are complete (single-copy and duplicated), fragmented, and missing?**

**Q9. Why would you expect a much higher percentage of duplicated BUSCOs in a Trinity assembly than in a genome assembly?**

**Q10. If a gene's BUSCO is missing from the transcriptome, does that mean the gene is absent from the genome? What else could explain it?**

## Wrapping up

You now have a quality-checked, assembled, and evaluated transcriptome. In a full genome annotation, this assembly would be aligned to the genome to define exon-intron structures (with a tool like PASA), combined with RNA-seq read alignments, ab initio gene predictions, and protein homology evidence, and then merged into a final set of gene models.

**Q11. Based on your FastQC, Trinity, and BUSCO results, how well would this transcriptome serve as evidence for annotating a genome? What would you do to improve it?** (Own data: consider how the tissue or tissues you sequenced might limit which genes are represented.)
