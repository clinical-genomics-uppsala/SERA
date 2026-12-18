#!/bin/bash

###########################
### SERVER-SPECIFIC OPTIONS
###########################
# please make sure that all softwares paths (Mosaik, samtools etc) are available from bash without specifying path

# Folders mounted into the singularity/apptainer containers
export SERA_BIND="-B /proj -B /vulpes";

# paths to softwares
export ROOT_PATH_JSNPMANIA="/proj/ngi2024001/nobackup/bin/wp1_haloplex-idt/design_and_ref_files/jSNPmania-0.0.7-SNAPSHOT-amplicons_v4";
export DOWNLOAD2FASTA="$SERA_PATH/bin/perlscript/download2fasta_moriarty.pl";
export ROOT_PATH_ANNOVAR="/annovar/2015Mar22/bin";
export ANNOVAR_MODULES="/proj/ngi2024001/nobackup/bin/wp1_haloplex-idt/design_and_ref_files/annovar/2015Mar22_20160706";

export SERA_SINGULARITY="/proj/ngi2024001/nobackup/bin/wp1_haloplex-idt/apptainer_cache/gmsuppsala_sera_1.0.0.simg"
export AMPLICONMAPPING_SINGULARITY="/proj/ngi2024001/nobackup/bin/wp1_haloplex-idt/apptainer_cache/gmsuppsala_ampliconmapping_0.0.1.simg"
# java flags, use quick accessible temp dir for increased performance
export PATH_JSNPMANIA="/jSNPmania-0.0.7-SNAPSHOT-amplicons_v4"
export JAVA_FLAGS="-Djava.io.tmpdir=$TMPDIR -Xmx16384m"

#Since you have allocated a whole node you have the whole scratch area on the node to yourself.
#Therefore, use the scratch area for the tmp directory:
export MOSAIK_TMP=$TMPDIR;  # set to empty if not desirable

# Include SLURM submit information (partition defaults to core)
SLURM_MISC_SETTINGS="-A ngi2024001";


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

# Aligner reference genome files
export GENOME_REF="/proj/ngi2024001/nobackup/bin/wp1_haloplex-idt/design_and_ref_files/bwa/BWA_0.7.10_refseq/hg19.with.mt.fasta";

# Reference genome sequence (fasta)
export GENOME_FASTA_REF="/proj/ngi2024001/nobackup/bin/wp1_haloplex-idt/design_and_ref_files/bwa/BWA_0.7.10_refseq/hg19.with.mt.fasta";

# Blast DB
export BLAST_DB="/proj/ngi2024001/nobackup/bin/wp1_haloplex-idt/design_and_ref_files/blastdb/human_genomic";

#NC to chr conversion
export NC2chr="$SERA_PATH/config/reference.hg19.Info";
