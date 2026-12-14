#!/bin/bash

# HT 12/02/19
# Script to make genome index for species
# 1 make directories
# 2 STAR INDICES
usage(){
cat << EOF
usage: $0 options

Script to make genome index for species

OPTIONS:
	-o	   output folder for all indices
	-c     path to merged contaminants fasta/fasta.gz file. Use instead of individual
	          rRNA, tRNA etc.
	-s   	 species to use (zebrafish, soon human and yeast, only used on cbu UIB)
	-p 	   path to phix fasta/fasta.gz file
	-r	   path to rrna fasta/fasta.gz file
	-n	   path to ncRNA fasta/fasta.gz file
	-t	   path to trna fasta/fasta.gz file
	-f         path to species whole genome fasta/fasta.gz file
	-g         path to species gtf file
	-G         path to use as output for species genome, if other than rest
	-S         path to STAR (default: ~/bin/STAR-2.7.0c/source/STAR)
	-m	   max cpus allowed (defualt 40)
	-R     maxRAM for genome (default: 300000000000, i.e. 30GB)
	-r	   genomeSAsparseD argument, default 1.
	-T     STAR temp dir, default -.
	-h	   this help message
example usage (easy): STAR_MAKE_INDEX.sh -o <out.dir> -s <in.species>

example usage (avanced): STAR_MAKE_INDEX.sh -o <out.dir> -p <in.fasta> -r <in.fasta> -n <in.fasta> -t <in.fasta> -g <in.fasta>

INFO:
To add new species download these 4 files for the species:
1 .GTF, 2. fasta genome, 3. trna (from trnascan) and 4. non coding rnas (from NONCODE)
Then add them to the species list in this script or input directly as arguments
EOF
}
phix=""
rRNA=""
maxCPU=60
maxRAM=300000000000
SAsparse=1
STAR=~/bin/STAR-2.7.0c/source/STAR
tRNA=""
ncRNA=""
contaminants=""
species=""
genomeGTF=""
genome=""
species=""
tmpStarDir="-"
while getopts ":o:s:p:r:R:a:c:n:t:f:g:G:S:m:T:h" opt; do
    case $opt in
    s)
	species=$OPTARG
	echo "-s using species: $OPTARG"
	;;
    p)
        phix=$OPTARG
        echo "-p phix path $OPTARG"
	;;
    r)
        rRNA=$OPTARG
        echo "-r path $OPTARG"
	;;
	  R)
        maxRAM=$OPTARG
        echo "-R maxRAM $OPTARG"
  ;;
	  a)
        SAsparse=$OPTARG
        echo "-R SAsparse $OPTARG"
	;;
    n)
        ncRNA=$OPTARG
        echo "-n ncRNA path $OPTARG"
	;;
    t)
        tRNA=$OPTARG
        echo "-t trna path $OPTARG"
	;;
    f)
        genome=$OPTARG
        echo "-f fasta genome $OPTARG"
	;;
	  c)
        contaminants=$OPTARG
        echo "-c contaminants fasta genome $OPTARG"
	;;
    g)
        genomeGTF=$OPTARG
        echo "-g gtf/gff genome $OPTARG"
	;;
    G)
        outGenome=$OPTARG
        echo "-G outGenome folder $OPTARG"
	;;

    o)
        out_dir=$OPTARG
        echo "-o output folder $OPTARG"
        ;;
    S)
        STAR=$OPTARG
        echo "-S STAR path $OPTARG"
        ;;
    m)
	      maxCPU=$OPTARG
	      echo "-m maxCPU: $OPTARG"
        ;;
    T)
	      tmpStarDir=$OPTARG
	      echo "-T tmpStarDir: $OPTARG"
        ;;
    h)
        usage
        exit
        ;;
    ?)
        echo "Invalid option: -$OPTARG"
        usage
        exit 1
        ;;
    esac
done

if [ "$genome" == "" ]; then
		echo "Genome fasta file not specified;"
		#exit 1
fi
if [ "$genomeGTF" == "" ]; then
	echo "Genome gtf/gff file not specified;"
	#exit 1
fi


# 1. mkdir
mainGenomeOut=${out_dir}/genomeDir/
if [ ! -z "$G" ]; then
      mainGenomeOut=${outGenome}
fi


if [ ! -d $out_dir ]; then
    mkdir $out_dir
fi

if [ ! -d ${out_dir}/PhiX_genomeDir ]; then
  if [ "$phix" != "" ]; then
        mkdir ${out_dir}/PhiX_genomeDir
  fi
fi

if [ ! -d ${out_dir}/rRNA_genomeDir ]; then
  if [ "$rRNA" != "" ]; then
        mkdir ${out_dir}/rRNA_genomeDir
  fi
fi

if [ ! -d ${out_dir}/ncRNA_genomeDir ]; then
  if [ "$ncRNA" != "" ]; then
        mkdir ${out_dir}/ncRNA_genomeDir
  fi
fi

if [ ! -d ${out_dir}/tRNA_genomeDir ]; then
  if [ "$tRNA" != "" ]; then
        mkdir ${out_dir}/tRNA_genomeDir
  fi
fi

if [ ! -d ${out_dir}/contaminants_genomeDir ]; then
  if [ "$contaminants" != "" ]; then
        mkdir ${out_dir}/contaminants_genomeDir
  fi
fi

if [ ! -d ${out_dir}/genomeDir ]; then
        mkdir ${out_dir}/genomeDir
fi

# 1: max cores, 2: currently used cores
function nCores()
{
	if (( $1 > $2 )); then
		echo $2
	else
		echo $1
	fi
}

#################### 2. make all star indices given #############################

# genome (--sjdbOverhang 72, 76-3(trim) - 1)
if [[ ${genome} != "" ]]; then
	echo ""; echo "Main genome index:"
	include_gtf_or_not="--sjdbGTFfile ${genomeGTF}"
	sjdbOverhang_to_use="--sjdbOverhang 72"
	if [[ ${genomeGTF} == "" ]]; then
    include_gtf_or_not=""
    sjdbOverhang_to_use=""
	else
		# STAR only uses exon rows for splice junctions; STAR 2.7.4a aborts ("munmap_chunk(): invalid pointer") on some
		# GTFs when CDS/start_codon/stop_codon rows are present (seen for NCBI RefSeq fungal annotations). Give STAR an
		# exon-only copy: identical junctions, no crash.
		mkdir -p ${mainGenomeOut}
		exonGTF="${mainGenomeOut}/exons_for_star.gtf"
		if [[ ${genomeGTF} == *.gz ]]; then catgtf="zcat"; else catgtf="cat"; fi
		$catgtf ${genomeGTF} | awk -F'\t' '!/^#/ && $3 == "exon"' > ${exonGTF}
		# GFF3 (exons linked by Parent=, no transcript_id "..."): STAR 2.7.4a reads only GTF attributes, so the index
		# would get 0 annotated junctions. --sjdbGTFtagExonParentTranscript Parent is not enough: exons shared by
		# several transcripts (Parent=t1,t2) become one fake transcript and junctions are lost. Write the exons as GTF
		# instead, one row per parent transcript, gene_id from the transcript row's Parent (else the transcript id).
		if ! grep -q 'transcript_id "' ${exonGTF} && grep -q 'Parent=' ${exonGTF}; then
			echo "Annotation is GFF3: converting exon rows to GTF for STAR (${exonGTF})"
			gff3Exons="${exonGTF}.gff3_exons"
			mv ${exonGTF} ${gff3Exons}
			$catgtf ${genomeGTF} | awk -F'\t' -v OFS='\t' '
				function attr(s, key,   n, i, kv) {
					n = split(s, kv, ";")
					for (i = 1; i <= n; i++) {
						sub(/^ +/, "", kv[i])
						if (index(kv[i], key "=") == 1) return substr(kv[i], length(key) + 2)
					}
					return ""
				}
				NR == FNR {
					if ($0 ~ /^##FASTA/) stop = 1
					if (stop || /^#/ || NF < 9 || $3 == "exon") next
					id = attr($9, "ID"); par = attr($9, "Parent")
					if (id != "" && par != "") { split(par, p, ","); tx2gene[id] = p[1] }
					next
				}
				{
					par = attr($9, "Parent")
					if (par == "") next
					n = split(par, tx, ",")
					for (i = 1; i <= n; i++) {
						if (tx[i] == "") continue
						gene = (tx[i] in tx2gene) ? tx2gene[tx[i]] : tx[i]
						print $1, $2, $3, $4, $5, $6, $7, $8, "gene_id \"" gene "\"; transcript_id \"" tx[i] "\";"
					}
				}' - ${gff3Exons} > ${exonGTF}
			rm -f ${gff3Exons}
			echo "GTF exon rows for STAR: $(wc -l < ${exonGTF})"
		fi
		include_gtf_or_not="--sjdbGTFfile ${exonGTF}"
	fi
	# STAR manual: small genomes need --genomeSAindexNbases min(14, log2(GenomeLength)/2 - 1)
	# (STAR's default 14 is too large for bacteria/yeast). Genome length = non-header characters of the fasta.
	if [[ ${genome} == *.gz ]]; then catg="zcat"; else catg="cat"; fi
	genome_len=$($catg ${genome} | grep -v '^>' | tr -d '\n\r' | wc -c)
	SA_main=$(awk -v n="$genome_len" 'BEGIN { v = int(log(n)/log(2)/2 - 1); if (v > 14) v = 14; if (v < 4) v = 4; print v }')
	# STAR manual: many references (fragmented assemblies) need --genomeChrBinNbits min(18, log2(max(GenomeLength /
	# NumberOfReferences, ReadLength))); with the default 18 every contig is padded to 2^18 bp (Toxoplasma gondii,
	# 2,265 contigs: 65.7 Mb became a 654 Mb padded genome and genome generation/mapping failed).
	n_refs=$($catg ${genome} | grep -c '^>')
	ChrBin_main=$(awk -v n="$genome_len" -v r="$n_refs" 'BEGIN { x = n / (r > 0 ? r : 1); if (x < 100) x = 100; v = int(log(x)/log(2)); if (v > 18) v = 18; print v }')
	echo "genome length: $genome_len, references: $n_refs -> genomeSAindexNbases $SA_main, genomeChrBinNbits $ChrBin_main"
	eval $STAR \
	--runMode genomeGenerate \
	--genomeFastaFiles ${genome} \
	--genomeSAindexNbases $SA_main \
	--genomeChrBinNbits $ChrBin_main \
	${include_gtf_or_not} \
	--genomeDir ${mainGenomeOut} \
	--runThreadN $(nCores $maxCPU 80) \
	${sjdbOverhang_to_use} \
	--limitGenomeGenerateRAM $maxRAM \
	--genomeSAsparseD $SAsparse \
	--outFileNamePrefix ${mainGenomeOut} \
	--outTmpDir ${tmpStarDir} || { echo "ERROR: STAR genomeGenerate failed for the genome index" >&2; exit 1; }
fi
# contaminants
if [[ $contaminants != "" ]]; then
	echo ""; echo "contamints index:"
	size=$(ls -la ${contaminants} |cut -d ' ' -f 5)
	SA=14
	if [ "60000000" -gt "$size" ]; then
		if [ "90000" -gt "$size" ]; then
			SA=7
		else
			SA=11
		fi
	fi

	eval $STAR \
	--runMode genomeGenerate \
	--genomeFastaFiles ${contaminants} \
	--genomeDir ${out_dir}/contaminants_genomeDir \
	--runThreadN $(nCores $maxCPU 40) \
	--limitGenomeGenerateRAM $(nCores $maxRAM 30000000000) \
	--genomeSAindexNbases $SA \
	--genomeChrBinNbits 11 \
	--outFileNamePrefix ${out_dir}/contaminants_genomeDir/ || { echo "ERROR: STAR genomeGenerate failed for the contaminants index" >&2; exit 1; }
fi

# phix (--genomeSAindexNbases 5 for small genome)
if [[ $phix != "" ]]; then
	echo ""; echo "phix index:"
	eval $STAR \
	--runMode genomeGenerate \
	--genomeFastaFiles ${phix} \
	--genomeDir ${out_dir}/PhiX_genomeDir \
	--runThreadN $(nCores $maxCPU 40) \
	--limitGenomeGenerateRAM $(nCores $maxRAM 80000000) \
	--genomeSAindexNbases 2 \
	--outFileNamePrefix ${out_dir}/PhiX_genomeDir/ || { echo "ERROR: STAR genomeGenerate failed for the phix index" >&2; exit 1; }
fi

# rrna (checked --genomeChrBinNbits log2(2462064000/1641376) for many sequences)
if [[ $rRNA != "" ]]; then
	echo ""; echo "rRNA index:"
	eval $STAR \
	--runMode genomeGenerate \
	--genomeFastaFiles ${rRNA} \
	--genomeDir ${out_dir}/rRNA_genomeDir \
	--runThreadN $(nCores $maxCPU 40) \
	--limitGenomeGenerateRAM $(nCores $maxRAM 300000000000) \
	--genomeChrBinNbits 11 || { echo "ERROR: STAR genomeGenerate failed for the rRNA index" >&2; exit 1; } # TODO Switch to 15? no dont think so from calculation
fi
# ncRNA (small genome 5)
if [[ $ncRNA != "" ]]; then
	echo ""; echo "ncRNA index:"
	eval $STAR \
	--runMode genomeGenerate \
	--genomeFastaFiles ${ncRNA} \
	--genomeDir ${out_dir}/ncRNA_genomeDir \
	--runThreadN $(nCores $maxCPU 40) \
	--limitGenomeGenerateRAM $(nCores $maxRAM 30000000000) \
	--genomeSAindexNbases 5 \
	--outFileNamePrefix ${out_dir}/ncRNA_genomeDir/ || { echo "ERROR: STAR genomeGenerate failed for the ncRNA index" >&2; exit 1; }
fi
# trna (mix of both, many sequences and small genome)
# Check SA index size is valid
if [[ $tRNA != "" ]]; then
	echo ""; echo "tRNA index:"
	SA=7
	size=($(wc -m $tRNA))
	if [ "100000" -gt "$size" ]; then
		if [ "90000" -gt "$size" ]; then
			SA=5
		else
			SA=6
		fi
	fi

	eval $STAR \
	--runMode genomeGenerate \
	--genomeFastaFiles $tRNA \
	--genomeDir ${out_dir}/tRNA_genomeDir \
	--runThreadN $(nCores $maxCPU 40) \
	--limitGenomeGenerateRAM $(nCores $maxRAM 10000000000) \
	--genomeSAindexNbases $SA \
	--genomeChrBinNbits 11 \
	--outFileNamePrefix ${out_dir}/tRNA_genomeDir/ || { echo "ERROR: STAR genomeGenerate failed for the tRNA index" >&2; exit 1; }
fi
