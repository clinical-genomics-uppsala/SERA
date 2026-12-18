#!/bin/bash

###########################
### SERVER-SPECIFIC OPTIONS
###########################
# please make sure that all softwares paths (Mosaik, samtools etc) are available from bash without specifying path

# Folders mounted into the singularity/apptainer containers
export SERA_BIND="-B /berkscale/cgu";

# berk does not set SNIC_TMP (and maybe not TMPDIR): use a tmp folder in the analysis folder
export SNIC_TMP="${SNIC_TMP:-$ROOT_PATH/tmp}";
export TMPDIR="${TMPDIR:-$SNIC_TMP}";
mkdir -p "$SNIC_TMP";

echo "\n\n-----------1-------------\n\n";

# paths to softwares
# jSNPmania and annovar run from inside the SERA image; ROOT_PATH_JSNPMANIA is only written to the log
export ROOT_PATH_JSNPMANIA="/jSNPmania-0.0.7-SNAPSHOT-amplicons_v4";
export DOWNLOAD2FASTA="$SERA_PATH/bin/perlscript/download2fasta_moriarty.pl";
export ROOT_PATH_ANNOVAR="/annovar/2015Mar22/bin";
export ANNOVAR_MODULES="/berkscale/cgu/data/ref_data/annovar";
export ANNOVAR_HUMANDB="/berkscale/cgu/data/ref_data/annovar/2015Mar22_20160706/annovar_humandb";

echo "\n\n-----------2-------------\n\n";

export SERA_SINGULARITY="/berkscale/cgu/bin/pipelines/wp1_haloplex-idt/singularity/gmsuppsala_sera_1.0.0.simg";
export AMPLICONMAPPING_SINGULARITY="/berkscale/cgu/bin/pipelines/wp1_haloplex-idt/singularity/gmsuppsala_ampliconmapping_0.0.1.simg";
# java flags, use quick accessible temp dir for increased performance
export PATH_JSNPMANIA="/jSNPmania-0.0.7-SNAPSHOT-amplicons_v4";
export JAVA_FLAGS="-Djava.io.tmpdir=$TMPDIR -Xmx16384m";

export MOSAIK_TMP=$TMPDIR;  # set to empty if not desirable

# Include SLURM submit information: no account needed on berk
export SERA_SLURM_PARTITION="cpu_high";
SLURM_MISC_SETTINGS="";

echo $SERA_SLURM_PARTITION;

###########################
### FILE LOCATIONS
###########################

# Blacklist file
export BLACKLIST_FILE="$SERA_PATH/res/blacklist_variantClusterAllvarPindel_20151110.txt";

# File with main trancripts
export MAIN_TRANSCRIPTS="$ROOT_PATH/refFiles/mainTranscripts.txt";

# Trimmomatic adapter file
export ILLUMINA_ADAPTER_TRIMMOMATIC="$ROOT_PATH/refFiles/TruSeq3-PE-2.fa";

# Trimmomatic path
export TRIMMOMATIC_JAR="/jar/trimmomatic-0.35.jar";

# Log file.
export LOG_FILE="$ROOT_PATH/seralog.xml";

# Genome build hg18 or hg19
export GENOME_BUILD="hg19";

# Aligner reference genome files (bwa index files must be next to it)
export GENOME_REF="/berkscale/cgu/data/ref_data/hg19/hg19.with.mt.fasta";

# Reference genome sequence (fasta; also used by GATK, so .fai and .dict must be next to it)
export GENOME_FASTA_REF="/berkscale/cgu/data/ref_data/hg19/hg19.with.mt.fasta";

# Blast DB
export BLAST_DB="/berkscale/cgu/data/ref_data/blastdb/hg19/human_genomic";

#NC to chr conversion
export NC2chr="$SERA_PATH/config/reference.hg19.Info";
