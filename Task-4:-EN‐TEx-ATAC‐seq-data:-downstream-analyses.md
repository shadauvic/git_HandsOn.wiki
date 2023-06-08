Tasks

# Question 1

Move to folder ATAC-seq, and create folders to store bigBed data files and peaks analyses files. Make sure the files are organized in a consistent way as done for ChIP-seq.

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

# download files bigbed narrow peak sigmoid and stomach for GRh38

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

For each tissue, run an intersection analysis using BEDTools: report 1) the number of peaks that intersect promoter regions, 2) the number of peaks that fall outside gene coordinates (whole gene body, not just the promoter regions). Hint: have a look at what we did [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.2.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-downstream-analyses#51-genes-with-peaks-of-h3k4me3-in-each-tissue) and [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.2.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-downstream-analyses#22-prepare-a-bed-file-with-gene-body-coordinates-of-protein-coding-genes).