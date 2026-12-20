#!/bin/bash

usage() {
  echo ""
  echo "Usage: $0 --query <query_sequences.fasta> --primary_species <Arabidopsis_proteins.fasta> --uniprot_plants <uniprot_sprot.fasta> --cfg <Plant-GO.cfg>"
  echo ""
  echo "Required arguments:"
  echo "  --query		Path to input proteins FASTA file"
  echo "  --primary_species	Path to primary species FASTA file (default: Arabidopsis thaliana)"
  echo "  --uniprot_plants	Path to plants SwissProt FASTA file (e.g., uniprot_sprot_plants.fasta)"
  echo "  --cfg			Path to Plant-GO config file"
  echo ""
  echo "Optional arguments:"
  echo "  --help            Display this help message and exit"
  echo ""
  exit 1
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --query)
      query="$2"
      shift 2
      ;;
    --primary_species)
      primary_species="$2"
      shift 2
      ;;
    --uniprot_plants)
      uniprot_plants="$2"
      shift 2
      ;;
    --cfg)
      cfg="$2"
      shift 2
      ;;
    --help)
      usage
      ;;
    * | -*)
      echo "Error: Invalid parameter: $1"
      usage
      ;;
  esac
done

#check required arguments
if [[ -z "$query" || -z "$primary_species" || -z "$uniprot_plants" || -z "$cfg" ]]; then
  echo "Error: Missing required arguments."
  usage
fi

working_dir=`pwd`

#resolve full paths
rp_query=`realpath $query`
rp_primary_species=`realpath $primary_species`
rp_uniprot_plants=`realpath $uniprot_plants`
rp_cfg=`realpath $cfg`
blast_path=`grep 'BLAST_PATH' $rp_cfg | awk '{print $1}' | sed 's/BLAST_PATH=//'`
SEQKIT_PATH=`grep 'SEQKIT_PATH' $rp_cfg | awk '{print $1}' | sed 's/SEQKIT_PATH=//'`

#create temporary working directory
species_name=`grep 'species_name' $rp_cfg | awk '{print $1}' | sed 's/species_name=//'`
mkdir -p tmp_$species_name
cd tmp_$species_name
#avoid duplicated sequences if query.reformat.fasta was created by a previous run (e.g., step 3 in the same directory)
if [[ -e query.reformat.fasta ]]; then
echo -e "\tWARNING: query.reformat.fasta already exists in tmp_$species_name; it will be regenerated"
fi
rm -f query.reformat.fasta* tmp_query.reformat.fasta*

#validating IDs format; temporary FASTA files
sed 's/ .*$//' $rp_query | sed '/^>/s/|/#/g' | sed '/^>/s/\./@/g' | sed 's/*$//' > tmp_query.reformat.fasta
sed 's/ .*$//' $rp_primary_species | sed '/^>/s/|/#/g' | sed '/^>/s/\./@/g' | sed 's/*$//' > primary_species.reformat.fasta
sed 's/ .*$//' $rp_uniprot_plants | sed '/^>/s/|/#/g' | sed '/^>/s/\./@/g' | sed 's/*$//' > uniprot_plants.reformat.fasta

#identifying and removing protein sequences with continuous, unknown amino acid positions (Xs >= 10)
grep -v '^>' tmp_query.reformat.fasta | grep -Eo 'X{10,}' | sort | uniq > Xs_patterns.txt
for pattern in `cat Xs_patterns.txt`; do $SEQKIT_PATH grep -s -r -p $pattern tmp_query.reformat.fasta | grep '>' | awk '{print $1}' | sed 's/>//'; done | sort | uniq > ProtIDs_significant_Xs.txt
grep '>' tmp_query.reformat.fasta | awk '{print $1}' | sed 's/>//' > tmp_query_IDs.txt
cat tmp_query_IDs.txt ProtIDs_significant_Xs.txt | sort | uniq -u > tmp_filtered_IDs.txt

#Reformating query file
split -l 25000 -a 1 tmp_filtered_IDs.txt list_
ls list_* > splits.txt
for file in `cat splits.txt`
do
$SEQKIT_PATH faidx tmp_query.reformat.fasta `cat $file` >> query.reformat.fasta
done
rm list_* splits.txt

#warning message
var1=`grep -c '>' tmp_query.reformat.fasta`
var2=`grep -c '>' query.reformat.fasta`
if [[ "$var1" != "$var2" ]]; then
echo -e "\tWARNING: Protein sequences containing 10 or more consecutive unknown positions (Xs) will not included in the analysis"
echo -e "\t         The file ProtIDs_significant_Xs.txt includes a list of these sequences"
fi
rm tmp_query.reformat.fasta Xs_patterns.txt tmp_query_IDs.txt tmp_filtered_IDs.txt

#BLAST database creation for protein inputs
mkdir -p blast_db
cd blast_db
#query
echo -e "\n\t#Building BLAST database for query sequences"
$blast_path/makeblastdb -in ../query.reformat.fasta -dbtype prot -hash_index -out $species_name -title $species_name
#primary species
echo -e "\t#Building BLAST database for primary species"
$blast_path/makeblastdb -in ../primary_species.reformat.fasta -dbtype prot -hash_index -out primary_species -title primary_species
#Plants SwissProt
echo -e "\t#Building BLAST database for plant UniProt-SwissProt sequences"
$blast_path/makeblastdb -in ../uniprot_plants.reformat.fasta -dbtype prot -hash_index -out uniprot_plants -title uniprot_plants

#BLASTP analysis
cd $working_dir/tmp_$species_name
threads=`grep 'threads' $rp_cfg | awk '{print $1}' | sed 's/threads=//'`
bs_filter=`grep 'bit_score' $rp_cfg | awk '{print $1}' | sed 's/bit_score=//'`
total_queries=`grep -c '>' query.reformat.fasta`
#list of IDs
grep '>' query.reformat.fasta | sed 's/>//' > tmp1.txt
printf 'gene%.0s\n' $(seq 1 $total_queries) > tmp2.txt
paste -d'_' tmp2.txt tmp1.txt tmp2.txt > tmp3.txt

#query against primary species
echo -e "\t#Running BLASTP against primary species"
$blast_path/blastp -db blast_db/primary_species -query query.reformat.fasta -max_target_seqs 10 -num_threads $threads -outfmt 6 -out blastp_$species_name-primary.outfmt6 &
blast_pid=$!  # Store PID of background BLAST process
#Monitor progress
sleep 20
while kill -0 $blast_pid 2>/dev/null; do
	if [[ -f "blastp_$species_name-primary.outfmt6" ]]; then
	last_query=$(tail -n 3 blastp_$species_name-primary.outfmt6 | head -n 1 | awk '{print $1}' )
	processed=$(grep -nP "gene_$last_query\_gene" tmp3.txt | sed 's/:/\t/' | awk '{print $1}')
	#processed=$(awk -v q="gene_$last_query\_gene" '$0 == q {print NR; exit}' tmp3.txt)
	#percent=$(awk "BEGIN {printf \"%.1f\", ($processed/$total_queries)*100}")
		if [[ "$processed" -ne "$last_processed" ]]; then
		percent=$(awk "BEGIN {printf \"%.1f\", ($processed/$total_queries)*100}")
		echo -e "\t\tQueries processed: \t${percent}%"
		last_processed=$processed
		fi
	else
	echo -e "\tWaiting for output file to be created..."
	fi
sleep 10
done
#final message after BLAST ends
if [[ -f "blastp_$species_name-primary.outfmt6" ]]; then
echo -e "\t\tQueries processed: \t 100%"
bs_threshold=`awk -v x="$bs_filter" '{if ($12 >= x) print $1}' blastp_$species_name-primary.outfmt6 | sort | uniq | wc -l`
echo -e "\tNumber of sequences with significant hits (bit score >= $bs_filter): \t$bs_threshold"
else
    echo "Error: Blast output file was never created."
fi
echo -e "\t#BLASTP against primary species completed."

#query against UniProt
echo -e "\n\n\t#Running BLASTP against plant UniProt-SwissProt sequences"
$blast_path/blastp -db blast_db/uniprot_plants -query query.reformat.fasta -max_target_seqs 10 -num_threads $threads -outfmt 6 -out blastp_$species_name-uniprot.outfmt6 &
blast_pid=$!  # Store PID of background BLAST process
#Monitor progress
sleep 20
while kill -0 $blast_pid 2>/dev/null; do
        if [[ -f "blastp_$species_name-uniprot.outfmt6" ]]; then
	last_query=$(tail -n 3 blastp_$species_name-uniprot.outfmt6 | head -n 1 | awk '{print $1}')
	processed=$(grep -nP "gene_$last_query\_gene" tmp3.txt | sed 's/:/\t/' | awk '{print $1}')
		if [[ "$processed" -ne "$last_processed" ]]; then
		percent=$(awk "BEGIN {printf \"%.1f\", ($processed/$total_queries)*100}")
		echo -e "\t\tQueries processed: \t${percent}%"
		last_processed=$processed
		fi
	else
        echo -e "\tWaiting for output file to be created..."
        fi
sleep 10
done
#final message after BLAST ends
if [[ -f "blastp_$species_name-uniprot.outfmt6" ]]; then
echo -e "\t\tQueries processed: \t 100%"
bs_threshold=`awk -v x="$bs_filter" '{if ($12 >= x) print $1}' blastp_$species_name-uniprot.outfmt6 | sort | uniq | wc -l`
echo -e "\tNumber of sequences with significant hits (bit score >= $bs_filter): \t$bs_threshold"
else
    echo "Error: Blast output file was never created."
fi
echo -e "\t#BLASTP against plant UniProt-SwissProt sequences completed."

#deleting temporary files
rm tmp*txt

#Reciprocal Blast Hit function enable
RBH=`grep 'RBH' $rp_cfg | awk '{print $1}' | sed 's/RBH=//'`
if [ "$RBH" == "YES" ]; then
echo -e "\n\n\tRBH function; BLASTP using $species_name as subject"
total_queries=`grep -c '>' primary_species.reformat.fasta`
#list of IDs
grep '>' primary_species.reformat.fasta | sed 's/>//' > tmp1.txt
printf 'gene%.0s\n' $(seq 1 $total_queries) > tmp2.txt
paste -d'_' tmp2.txt tmp1.txt tmp2.txt > tmp3.txt

#primary species as query
echo -e "\t#Running BLASTP: primary species against $species_name"
$blast_path/blastp -db blast_db/$species_name -query primary_species.reformat.fasta -max_target_seqs 10 -num_threads $threads -outfmt 6 -out blastp_primary-$species_name.outfmt6 &
blast_pid=$!  # Store PID of background BLAST process
#Monitor progress
sleep 20
while kill -0 $blast_pid 2>/dev/null; do
        if [[ -f "blastp_primary-$species_name.outfmt6" ]]; then
	last_query=$(tail -n 3 blastp_primary-$species_name.outfmt6 | head -n 1 | awk '{print $1}')
	processed=$(grep -nP "gene_$last_query\_gene" tmp3.txt | sed 's/:/\t/' | awk '{print $1}')
		if [[ "$processed" -ne "$last_processed" ]]; then
		percent=$(awk "BEGIN {printf \"%.1f\", ($processed/$total_queries)*100}")
		echo -e "\t\tQueries processed: \t${percent}%"
		last_processed=$processed
		fi
	else
	echo -e "\tWaiting for output file to be created..."
	fi
sleep 10
done
#final message after BLAST ends
if [[ -f "blastp_primary-$species_name.outfmt6" ]]; then
echo -e "\t\tQueries processed: \t 100%"
bs_threshold=`awk -v x="$bs_filter" '{if ($12 >= x) print $1}' blastp_primary-$species_name.outfmt6 | sort | uniq | wc -l`
echo -e "\tNumber of sequences with significant hits (bit score >= $bs_filter): \t$bs_threshold"
else
    echo "Error: Blast output file was never created."
fi
echo -e "\t#RBH completed."

fi

#Selecting highest value per query
echo -e "\n\tFiltering BLASTP results..."
for blastp_file in `ls blastp_*.outfmt6 | sed 's/\.outfmt6//'`
do
awk -v x="$bs_filter" '$12 >= x { 
    if ($1 in best) {
        if ($12 > best[$1]) {
            best[$1] = $12
            line[$1] = $0
        }
    } else {
        best[$1] = $12
        line[$1] = $0
    }
}
END {
    for (id in line) {
        print line[id]
    }
}' $blastp_file.outfmt6 > $blastp_file.filtered.outfmt6
done

#Reciprocal Blast Hit function enable
RBH=`grep 'RBH' $rp_cfg | awk '{print $1}' | sed 's/RBH=//'`
if [ "$RBH" == "YES" ]; then
#extract query-subject pairs
awk '{print $1"###"$2}' blastp_$species_name-primary.filtered.outfmt6 > tmp_pairs_A.txt
awk '{print $2"###"$1}' blastp_primary-$species_name.filtered.outfmt6 > tmp_pairs_B.txt
#pairs present in both files
sort tmp_pairs_A.txt tmp_pairs_B.txt | uniq -d > tmp_reciprocal_pairs.txt
#format the original BLAST output to allow matching
awk -v OFS="###" '{print $1, $2, $0}' blastp_$species_name-primary.filtered.outfmt6 > tmp_indexed_A.txt
#extract lines where query-subject pair is in reciprocal list
awk -F'###' 'FNR==NR {r[$1"###"$2]; next} (($1"###"$2) in r) {print $3}' tmp_reciprocal_pairs.txt tmp_indexed_A.txt > RBH_$species_name-primary.outfmt6
#deleting temporary files
rm tmp_*txt
fi

