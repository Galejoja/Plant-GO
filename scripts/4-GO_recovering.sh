#!/bin/bash

usage() {
  echo ""
  echo "Usage: $0 --blastp_primary <blastp_query-primary.filtered.outfmt6> --blastp_uniprot <blastp_query-uniprot.filtered.outfmt6> --iprs <query.iprs.tsv> --primary_gaf <primary_species.gaf> --uniprot_gaf <goa_uniprot.gaf> --cfg <Plant-GO.cfg>"
  echo ""
  echo "Required arguments:"
  echo "  --blastp_primary		Path to BLASTP filtered results against the primary species or RBH (output format 6)"
  echo "  --blastp_uniprot		Path to BLASTP filtered results against the plant sequences in UniProt (output format 6)"
  echo "  --iprs			Path to InterProScan anaysis results (tsv format)"
  echo "  --primary_gaf			Path to the filtered GO Association File (GAF) for the primary species (output of first script; e.g., goa_primary-mod.gaf)"
  echo "  --uniprot_gaf			Path to the filtered GO Association File (GAF) for plant sequences in UniProt (output of first script; e.g., goa_uniprot_plants.gaf)"
  echo "  --cfg				Path to Plant-GO config file"
  echo ""
  echo "Optional arguments:"
  echo "  --help            Display this help message and exit"
  echo ""
  exit 1
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --blastp_primary)
      blastp_primary="$2"
      shift 2
      ;;
    --blastp_uniprot)
      blastp_uniprot="$2"
      shift 2
      ;;
    --iprs)
      iprs="$2"
      shift 2
      ;;
    --primary_gaf)
      primary_gaf="$2"
      shift 2
      ;;
    --uniprot_gaf)
      uniprot_gaf="$2"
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
if [[ -z "$blastp_primary" || -z "$blastp_uniprot" || -z "$iprs" || -z "$primary_gaf" || -z "$uniprot_gaf" || -z "$cfg" ]]; then
  echo "Error: Missing required arguments."
  usage
fi

working_dir=`pwd`

#modified full paths to be replaced in the R script
rp_blastp_primary=`realpath $blastp_primary | sed 's/\//@@@/g'`
rp_blastp_uniprot=`realpath $blastp_uniprot | sed 's/\//@@@/g'`
rp_iprs=`realpath $iprs | sed 's/\//@@@/g'`
rp_primary_gaf=`realpath $primary_gaf | sed 's/\//@@@/g'`
rp_uniprot_gaf=`realpath $uniprot_gaf | sed 's/\//@@@/g'`
rp_cfg=`realpath $cfg`

#additional variables
tax_id=`grep 'tax_id' $rp_cfg | awk '{print $1}' | sed 's/tax_id=//'`
R_path=`grep 'R_PATH' $rp_cfg | awk '{print $1}' | sed 's/R_PATH=//'`
date_c14=`date '+%Y%m%d'`

#create temporary working directory
species_name=`grep 'species_name' $rp_cfg | awk '{print $1}' | sed 's/species_name=//'`
mkdir tmp_$species_name

#temporal Rscript for the selected inputs
#Standard analysis
RBH=`grep 'RBH' $rp_cfg | awk '{print $1}' | sed 's/RBH=//'`
Rscript=`grep 'Plant-GO_PATH' $rp_cfg | awk '{print $1}' | sed 's/Plant-GO_PATH=//'`
if [ "$RBH" == "NO" ]; then
sed -E "s/BLASTP_PRIMARY/$rp_blastp_primary/" $Rscript/Rscript_GO_recovering.R | sed -E "s/BLASTP_UNIPROT/$rp_blastp_uniprot/" | sed -E "s/IPRS/$rp_iprs/" | sed -E "s/PRIMARY_GAF/$rp_primary_gaf/" | sed -E "s/UNIPROT_GAF/$rp_uniprot_gaf/" | sed 's/@@@/\//g' | sed -E "s/TAX_ID/taxon:$tax_id/" | sed 's/EVIDENCE_CODE/ISS/' | sed -E "s/DATE_C14/$date_c14/" > tmp_Rscript_GO_recovering.R
fi
#Reciprocal Blast Hit function enable
RBH=`grep 'RBH' $rp_cfg | awk '{print $1}' | sed 's/RBH=//'`
if [ "$RBH" == "YES" ]; then
sed -E "s/BLASTP_PRIMARY/$rp_blastp_primary/" $Rscript/Rscript_GO_recovering.R | sed -E "s/BLASTP_UNIPROT/$rp_blastp_uniprot/" | sed -E "s/IPRS/$rp_iprs/" | sed -E "s/PRIMARY_GAF/$rp_primary_gaf/" | sed -E "s/UNIPROT_GAF/$rp_uniprot_gaf/" | sed 's/@@@/\//g' | sed -E "s/TAX_ID/taxon:$tax_id/" | sed 's/EVIDENCE_CODE/ISO/' | sed -E "s/DATE_C14/$date_c14/" > tmp_Rscript_GO_recovering.R
fi

#Recovering GO terms for significant hits
$R_path/Rscript tmp_Rscript_GO_recovering.R

#GAF; final format
echo -e "\n\t###\tGenerating GAF file for $species_name\n"
echo -e "!gaf-version: 2.2\n!generated-by: Plant-GO script. Redundant functional annotation for $species_name created by the Plant-GO pipeline.\n!date-generated: `date '+%Y-%m-%d'`" > gaf_header.txt
sort GO_table.gaf | sort | uniq > tmp_GO_table.gaf
cat gaf_header.txt tmp_GO_table.gaf | sed 's/||/|/g' | sed 's/#/|/g' | sed 's/@/\./g' > $species_name.gaf

#generating non-redundant GO annotation
echo -e "Protein_ID\tGO_term" > $species_name.nr.tab
grep -v '!' $species_name.gaf | awk '{print $2, $5}' | sort | uniq | sed 's/ /\t/' >> $species_name.nr.tab

#final message
echo -e "\n\t###\tGAF Redundant file:\t\t\033[0;36m$species_name.gaf\033[0m"
echo -e "\t###\tNon-redundant GO list:\t\t\033[0;36m$species_name.nr.tab\n"

rm tmp_Rscript_GO_recovering.R *_table.gaf gaf_header.txt
