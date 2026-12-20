#!/bin/bash

usage() {
  echo ""
  echo "Usage: $0 --query <query_sequences.fasta> --cfg <Plant-GO.cfg>"
  echo ""
  echo "Required arguments:"
  echo "  --query		Path to input proteins FASTA file"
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
if [[ -z "$query" || -z "$cfg" ]]; then
  echo "Error: Missing required arguments."
  usage
fi

#resolve full paths
rp_query=`realpath $query`
rp_cfg=`realpath $cfg`
iprs_path=`grep 'IPRS_PATH' $rp_cfg | awk '{print $1}' | sed 's/IPRS_PATH=//'`
SEQKIT_PATH=`grep 'SEQKIT_PATH' $rp_cfg | awk '{print $1}' | sed 's/SEQKIT_PATH=//'`

#create temporary working directory
species_name=`grep 'species_name' $rp_cfg | awk '{print $1}' | sed 's/species_name=//'`
mkdir -p tmp_$species_name
cd tmp_$species_name
#avoid duplicated sequences if query.reformat.fasta was created by a previous run (e.g., step 2 in the same directory)
if [[ -e query.reformat.fasta ]]; then
echo -e "\tWARNING: query.reformat.fasta already exists in tmp_$species_name; it will be regenerated"
fi
rm -f query.reformat.fasta* tmp_query.reformat.fasta*

#validating query IDs format
sed 's/ .*$//' $rp_query | sed '/^>/s/|/#/g' | sed '/^>/s/\./@/g' | sed 's/*$//' > tmp_query.reformat.fasta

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
echo -e "\t         The file ProtIDs_significant_Xs.txt includes a list of these sequences\n"
fi

#replacing internal periods (.) or stop codons
sed  -i 's/\./X/g' query.reformat.fasta
echo -e "\tWARNING: Any protein sequences containing periods (.) will have them replaced with X"

rm tmp_query.reformat.fasta Xs_patterns.txt tmp_query_IDs.txt tmp_filtered_IDs.txt

#split protein fasta
iprs_split=`grep 'iprs_split' $rp_cfg | awk '{print $1}' | sed 's/iprs_split=//'`
grep '>' query.reformat.fasta | awk '{print $1}' | sed 's/>//' > tmp_IDs.txt
split -l $iprs_split -a 1 tmp_IDs.txt list_
ls list_* > splits.txt
splits=`wc -l splits.txt | awk '{print $1}'`

rm -f iprs_failed_jobs.txt

#extracting sequences subsets
for file in `cat splits.txt`
do
$SEQKIT_PATH faidx query.reformat.fasta `cat $file` > $file.fasta
done
echo -e "\t#Query FASTA was successfully split into $splits files"

#InterProScan analysis
echo -e "\t#Running InterProScan analysis"
echo -e "\tstart:\t\t`date`"
#parallel jobs limit function
N=2	#maximum number of InterProScan jobs to avoid overwhelming the system
tmpfifo="/tmp/iprs_fifo_$$"
mkfifo "$tmpfifo"
exec 9<>"$tmpfifo"
rm "$tmpfifo"

#fill the job slots
for ((i=0; i<N; i++)); do
    echo "" >&9
done

#monitor progress
processed=0
(
while [[ $processed -lt $splits ]]; do
current=$(ls list_*.iprs.tsv 2>/dev/null | wc -l)
        if [[ $current -gt $processed ]]; then
        processed=$current
        echo -e "\t\t$processed out of $splits jobs have been processed"
        fi
sleep 2
done
) &
monitor_pid=$!

#Array to track background job PIDs
pids=()
error_flag=0

#launch InterProScan in background
for file in `cat splits.txt`
do
read -u9	#wait for a free slot
{
$iprs_path -i $file.fasta -goterms -f tsv -o $file.iprs.tsv > $file.log 2>&1
status=$?
	if [[ $status -ne 0 ]]; then
	echo "ERROR: InterProScan failed for $file.fasta (exit code $status)" >&2
	echo "$file" >> iprs_failed_jobs.txt
	kill $monitor_pid 2>/dev/null	#stop progress monitor
	kill 0 	#kills all jobs in the current process group
	exit 231
	fi

echo "" >&9	#release the slot
} &
pids+=($!)	#store background job PID
done

wait	#waits for all background jobs to finish

exec 9>&-	#close the FIFO

if [ -s iprs_failed_jobs.txt ]; then
echo -e "\nERROR: One or more InterProScan jobs failed. Check 'iprs_failed_jobs.txt and logs for details"
exit 1
fi

echo -e "\nAll InterProScan jobs completed succesfully"
echo -e "\tend:\t\t`date`"

#splits output into a single file
cat list_*.iprs.tsv > $species_name.iprs.tsv
cat list*log > iprs.log

#deleting temporary files
rm  list_* tmp_IDs.txt splits.txt
