#!/bin/bash

usage() {
  echo ""
  echo "Usage: $0 --uniprot_dat <uniprot_sprot.dat> --uniprot_fasta <uniprot_sprot.fasta> --uniprot_gaf <goa_uniprot_all.gaf> --primary_gaf <gene_association.gaf> --cfg <Plant-GO.cfg>"
  echo ""
  echo "Required arguments:"
  echo "  --uniprot_dat		Path to UniProt taxonomic division file (e.g., uniprot_sprot_plants.dat)"
  echo "  --uniprot_fasta	Path to UniProt-SwissProt FASTA file (e.g., uniprot_sprot.fasta)"
  echo "  --uniprot_gaf		Path to GO Association File (GAF) for proteins in the UniProt (GAF format 2.2 is required; e.g., goa_uniprot_gcrp.gaf)"
  echo "  --primary_gaf		Path to GO Association File (GAF) for the primary species (GAF format 2.2 is required; e.g., gene_association.gaf from TAIR)"
  echo "  --cfg			Path to Plant-GO config file"
  echo ""
  echo "Optional arguments:"
  echo "  --help            Display this help message and exit"
  echo ""
  exit 1
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --uniprot_dat)
      uniprot_dat="$2"
      shift 2
      ;;
    --uniprot_fasta)
      uniprot_fasta="$2"
      shift 2
      ;;
    --uniprot_gaf)
      uniprot_gaf="$2"
      shift 2
      ;;
    --primary_gaf)
      primary_gaf="$2"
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
if [[ -z "$uniprot_dat" || -z "$uniprot_fasta" || -z "$uniprot_gaf" || -z "$primary_gaf" || -z "$cfg" ]]; then
  echo "Error: Missing required arguments."
  usage
fi

#resolve full paths
rp_uniprot_dat=`realpath $uniprot_dat`
rp_uniprot_fasta=`realpath $uniprot_fasta`
rp_uniprot_gaf=`realpath $uniprot_gaf`
rp_primary_gaf=`realpath $primary_gaf`
rp_cfg=`realpath $cfg`

#script to recover the information of the "ID", "OC", and "OS" fields from the dat file		#05/09/2025
awk '
BEGIN { OFS="\t" }
/^ID/ { id=$2 }
/^OS/ { os=substr($0, 4); gsub(/^[ \t]+|[ \t]+$/, "", os); gsub(/[ \t]+/, "_", os) }
/^OC/ { oc=(oc ? oc ";" substr($0, 4) : substr($0, 4)); gsub(/^[ \t]+|[ \t]+$/, "", oc) }
/^\/\// {
    gsub(/[ \t]+/, " ", oc);  # Remove multiple spaces in OC
    gsub(/; /, ";", oc);      # Remove space after semicolons in OC
    print id, os, oc;
    oc=""; os=""; id="";
}
' $rp_uniprot_dat | sed 's/\.//g' | sed 's/;;/;/g' | sed 's/ /_/g' > tmp1_uniprot_sprot_plants.tab

#excluding primary species SwissProt records
primary_species=`grep 'primary_species' $rp_cfg | awk '{print $1}' | sed 's/primary_species=//'`
grep -v $primary_species tmp1_uniprot_sprot_plants.tab > tmp2_uniprot_sprot_plants.tab

#UniProt IDs
grep '>' $rp_uniprot_fasta | awk '{print $1}' | sed 's/>//' | sed 's/|/\t/g'> tmp3_uniprot_sprot.IDs.txt

#recovering plant IDs
SEQKIT_PATH=`grep 'SEQKIT_PATH' $rp_cfg | awk '{print $1}' | sed 's/SEQKIT_PATH=//'`
awk 'FNR==NR {keys[$1]; next} ($3 in keys)' tmp2_uniprot_sprot_plants.tab tmp3_uniprot_sprot.IDs.txt | sed 's/\t/#/g' > tmp4_IDs.txt
sed 's/|/#/g' $rp_uniprot_fasta > tmp_uniprot_sprot.fasta
$SEQKIT_PATH faidx tmp_uniprot_sprot.fasta `cat tmp4_IDs.txt` > uniprot_sprot_plants.fasta && echo -e "\n\t#Plants UniProt-SwissProt dataset successfully created" &&
sequences=`grep -c '>' uniprot_sprot_plants.fasta`; echo -e "\t#the filtered dataset includes $sequences sequences"

#Reformating ID names
sed -i 's/#/|/g' uniprot_sprot_plants.fasta

#Filtering UniProt GAF file
echo -e "\n\t#Filtering UniProt GAF file to extract GO annotations for plant sequences"
grep '>' uniprot_sprot_plants.fasta | sed 's/>//' | sed 's/|/\t/g' > tmp5_uniprot_plants.txt
awk 'FNR==NR {keys[$2]; next} ($2 in keys)' tmp5_uniprot_plants.txt $rp_uniprot_gaf > tmp_goa_uniprot_plants.gaf
#GAF header
echo -e "!gaf-version: 2.2\n!generated-by: Plant-GO script. Filtered version of the UniProt-SwissProt including only plant sequences.\n!date-generated: `date '+%Y-%m-%d'`" > goa_uniprot_plants.gaf
#GAF file filtered by Evidence Code; GO terms Inferred from Electronic Annotation (IEA) were discarded
grep -v "^!" tmp_goa_uniprot_plants.gaf | awk '{if ($7 != "IEA") print $0}' >> goa_uniprot_plants.gaf

#Filtering primary species GAF file
echo -e "\n\t#Filtering GAF file for the primary species\n"
echo -e "!gaf-version: 2.2\n!generated-by: Plant-GO script. Filtered version of the user-provided GAF file for the primary species.\n!date-generated: `date '+%Y-%m-%d'`" > goa_primary-mod.gaf
#GAF file filtered by Evidence Code; GO terms Inferred from Electronic Annotation (IEA) were discarded
grep -v "^!" $rp_primary_gaf | awk '{if ($7 != "IEA") print $0}' >> goa_primary-mod.gaf

#validating IDs for the GAF files
sed -i 's/|/#/g' goa_uniprot_plants.gaf
sed -i 's/\./@/g' goa_uniprot_plants.gaf
sed -i 's/|/#/g' goa_primary-mod.gaf
sed -i 's/\./@/g' goa_primary-mod.gaf

#deleting temporary files
rm tmp1_uniprot_sprot_plants.tab tmp2_uniprot_sprot_plants.tab tmp3_uniprot_sprot.IDs.txt tmp4_IDs.txt tmp_uniprot_sprot.fasta tmp_uniprot_sprot.fasta.fai tmp5_uniprot_plants.txt tmp_goa_uniprot_plants.gaf
