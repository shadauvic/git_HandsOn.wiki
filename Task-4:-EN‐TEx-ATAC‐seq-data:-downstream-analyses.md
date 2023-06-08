# Question 1

Move to folder ATAC-seq, and create folders to store bigBed data files and peaks analyses files. Make sure the files are organized in a consistent way as done for ChIP-seq.

```Shell
cd epigenomics_uvic/ATAC-seq
mkdir analyses annotation data
```

# Question 2

Retrieve from a newly generated metadata file ATAC-seq peaks (bigBed narrow, pseudoreplicated peaks, assembly GRCh38) for stomach and sigmoid_colon for the same donor used in the previous sections. Hint: have a look at what we did [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.1.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-how-to-navigate-the-portal-and-run-the-chipnf-pipeline#2-how-to-find-experiments-and-programmatically-download-files-from-the-encode-portal-). Make sure your md5sum values coincide with the ones provided by ENCODE.

```Shell
cd bin/
wget http://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bigBedToBed
chmod a+x  ./bigBedToBed
PATH=$PATH:/epigenomics_uvic/bin/
```
 
```Shell
../bin/download.metadata.sh "https://www.encodeproject.org/metadata/?status=released&internal_tags=ENTEx&assay_title=ATAC-seq&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&searchTerm=ENCDO451RUA&type=Experiment"
```

```Shell
../bin/download.metadata.sh "https://www.encodeproject.org/metadata/?type=Experiment&replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&assembly=GRCh38&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&assay_slims=DNA+binding" 
```

download files bigbed narrow peak sigmoid and stomach for GRh38

```Shell
grep bigBed_narrowPeak  metadata.tsv | grep pseudorepl | grep -i grch38|grep sigmoid | awk 'BEGIN{OFS="\t"}{print $24 }'
grep bigBed_narrowPeak  metadata.tsv | grep pseudorepl | grep -i grch38|grep stomach | awk 'BEGIN{OFS="\t"}{print $24 }'
```

```Shell
grep bigBed_narrowPeak  metadata.tsv | grep pseudorepl | grep -i grch38|grep sigmoid | awk 'BEGIN{OFS="\t"}{print $24 }' | while read filename; do echo "Filename: '$filename'"; echo "Downloading '$filename'"; wget -P data/bigBed.files "$filename"; done
grep bigBed_narrowPeak  metadata.tsv | grep pseudorepl | grep -i grch38|grep stomach | awk 'BEGIN{OFS="\t"}{print $24 }' | while read filename; do echo "Filename: '$filename'"; echo "Downloading '$filename'"; wget -P data/bigBed.files "$filename"; done
```


```Shell
# check md5 sum
md5sum md5sum data/bigBed.files/*
grep bigBed_narrowPeak  metadata.tsv | grep pseudorepl | grep -i grch38|grep sigmoid | awk 'BEGIN{OFS="\t"}{print 3 }'
grep bigBed_narrowPeak  metadata.tsv | grep pseudorepl | grep -i grch38|grep stomac | awk 'BEGIN{OFS="\t"}{print 3 }'
```


# Question 3

For each tissue, run an intersection analysis using BEDTools:
## Question 3.1

1) report the number of peaks that intersect promoter regions, 

## Question 3.2

2) report the number of peaks that fall outside gene coordinates (whole gene body, not just the promoter regions). Hint: have a look at what we did [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.2.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-downstream-analyses#51-genes-with-peaks-of-h3k4me3-in-each-tissue) and [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.2.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-downstream-analyses#22-prepare-a-bed-file-with-gene-body-coordinates-of-protein-coding-genes).

```Shell

mkdir -p analyses/peaks.analysis

grep -F "bigBed_narrowPeak" metadata.tsv |grep -F "pseudoreplicated_peaks" |grep -F "GRCh38" |awk 'BEGIN{FS=OFS="\t"}{print $1, $11, $23}' |sort -k2,2 -k1,1r |sort -k2,2 -u > analyses/bigBed.peaks.ids.txt


cut -f1 analyses/bigBed.peaks.ids.txt |while read filename; do   bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed; done
############
# Task 4   #
############


mkdir annotation/
# promoters
wget -P annotation/ "https://public-docs.crg.es/rguigo/Data/bborsari/UVIC/epigenomics_course/gencode.v24.protein.coding.non.redundant.TSS.bed"
# gene body
wget -P annotation "https://www.encodeproject.org/files/gencode.v24.primary_assembly.annotation/@@download/gencode.v24.primary_assembly.annotation.gtf.gz"
gzip -d annotation/gencode.v24.primary_assembly.annotation.gtf.gz
awk '$3=="gene"' annotation/gencode.v24.primary_assembly.annotation.gtf |\
grep -F "protein_coding" |\
cut -d ";" -f1 |\
awk 'BEGIN{OFS="\t"}{print $1, $4, $5, $10, 0, $7, $10}' |\
sed 's/\"//g' |\
awk 'BEGIN{FS=OFS="\t"}$1!="chrM"{$2=($2-1); print $0}' > annotation/gencode.v24.protein.coding.gene.body.bed


# promoter
cut -f-2 analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -b data/bed.files/"$filename".bed -u |\
  cut -f7 |\
  sort -u > analyses/peaks.analysis/genes.with.peaks."$tissue".promoter.txt
done

# count promoter stomach
wc -l analyses/peaks.analysis/genes.with.peaks.stomach.promoter.txt
# count promoter sigmoid
wc -l analyses/peaks.analysis/genes.with.peaks.sigmoid_colon.promoter.txt


# gene body
cut -f-2 analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a annotation/gencode.v24.protein.coding.gene.body.bed -b data/bed.files/"$filename".bed -u |\
  sort -u > analyses/peaks.analysis/genes.with.peaks."$tissue".genebody.bed
done

# gene body
cut -f-2 analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a annotation/gencode.v24.protein.coding.gene.body.bed -b data/bed.files/"$filename".bed -u |\
  cut -f7 |\
  sort -u > analyses/peaks.analysis/genes.with.peaks."$tissue".genebody.txt
done

# count gene body stomach
wc -l analyses/peaks.analysis/genes.with.peaks.stomach.genebody.txt
# count  gene body sigmoid
wc -l analyses/peaks.analysis/genes.with.peaks.sigmoid_colon.genebody.txt
```
