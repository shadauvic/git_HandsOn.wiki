
From section [4.](https://github.com/bborsari/epigenomics_uvic/wiki/4.-EN%E2%80%90TEx-ATAC%E2%80%90seq-data:-downstream-analyses), you should have obtained a set of ATAC-seq peaks in stomach and sigmoid_colon that lie outside gene coordinates.

We will use these peaks as a starting point to build a catalogue of distal regulatory regions.

# Question 1

Task 1: Create a folder regulatory_elements inside epigenomics_uvic. This will be the folder where you store all your subsequent results.

```Shell
mkdir regulatory_elements/
cd regulatory_elements/
```


# Question 2

Task 2: Distal regulatory regions are usually found to be flanked by both H3K27ac and H3K4me1.  
From your starting catalogue of open regions in each tissue, select those that overlap peaks of H3K27ac AND H3K4me1 in the corresponding tissue.   
You will get a list of candidate distal regulatory elements for each tissue.  
How many are they?

```Shell
mkdir -p data/bigBed.files
# download meta data
../bin/download.metadata.sh "https://www.encodeproject.org/metadata/?replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&status=submitted&status=in+progress&assay_title=Histone+ChIP-seq&target.label=H3K27ac&target.label=H3K4me1&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&type=Experiment"
```


```Shell
#  extract the file name from the meta data for H3K27ac and H3K4me1 regarding sigmoid colon and stomach
mkdir -p analyses/peaks.analysis

grep -E -- "H3K27ac"  metadata.tsv | grep -E -- "stomach" | grep GRCh38| grep bigBed_narrowPeak | grep pseudoreplicated_peaks | awk 'BEGIN{OFS="\t"}{print $1, $11, $23 }' | sort -k2,2 -k1,1r  | sort -k2,2 -u > analyses/peaks.analysis/stomach.H3K27ac.peaks.ids.txt

grep -E -- "H3K4me1"  metadata.tsv | grep -E -- "stomach" | grep GRCh38| grep bigBed_narrowPeak | grep pseudoreplicated_peaks | awk 'BEGIN{OFS="\t"}{print $1, $11, $23 }' | sort -k2,2 -k1,1r  | sort -k2,2 -u > analyses/peaks.analysis/stomach.H3K4me1.peaks.ids.txt

grep -E -- "H3K27ac"  metadata.tsv | grep -E -- "sigmoid" | grep GRCh38| grep bigBed_narrowPeak | grep pseudoreplicated_peaks | awk 'BEGIN{OFS="\t"}{print $1, $11, $23 }' | sort -k2,2 -k1,1r  | sort -k2,2 -u > analyses/peaks.analysis/sigmoid.H3K27ac.peaks.ids.txt

grep -E -- "H3K4me1"  metadata.tsv | grep -E -- "sigmoid" | grep GRCh38| grep bigBed_narrowPeak | grep pseudoreplicated_peaks | awk 'BEGIN{OFS="\t"}{print $1, $11, $23 }' | sort -k2,2 -k1,1r  | sort -k2,2 -u > analyses/peaks.analysis/sigmoid.H3K4me1.peaks.ids.txt

cd  analyses/peaks.analysis/
cat sigmoid.H3K27ac.peaks.ids.txt  sigmoid.H3K4me1.peaks.ids.txt  stomach.H3K27ac.peaks.ids.txt  stomach.H3K4me1.peaks.ids.txt > all.peaks.txt
cd -
```



```Shell
# quick md5sum check
grep -E -- "H3K27ac|H3K4me1"  metadata.tsv | grep -E -- "sigmoid|stomach" | grep GRCh38| grep bigBed_narrowPeak | grep pseudoreplicated_peaks | awk 'BEGIN{FS=OFS="\t"}{print $1, $11, $23}' 
md5sum data/bigBed.files/*.bigBed
```


```Shell
# download the bedfile related to H3K27ac sigmoid colon
grep H3K27ac metadata.tsv | grep sigmoid | grep GRCh38| grep bigBed_narrowPeak | grep pseudoreplicated_peaks | awk 'BEGIN{OFS="\t"}{print $1, $11, $23 }' | sort -k2,2 -k1,1r  | sort -k2,2 -u | awk 'BEGIN{OFS="\t"}{print $1 }'| while read filename; do echo "Filename: '$filename'"; echo "Downloading '$filename'"; wget  "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed" -O data/bigBed.files/sigmoid.H3K27ac.$filename.bigBed ; done

# retrieve the bed files related to H3K4me1 sigmoid colon
grep H3K4me1 metadata.tsv | grep sigmoid | grep GRCh38| grep bigBed_narrowPeak | grep pseudoreplicated_peaks | awk 'BEGIN{OFS="\t"}{print $1, $11, $23 }' | sort -k2,2 -k1,1r  | sort -k2,2 -u | awk 'BEGIN{OFS="\t"}{print $1 }'| while read filename; do echo "Filename: '$filename'"; echo "Downloading '$filename'"; wget  "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed" -O data/bigBed.files/sigmoid.H3K4me1.$filename.bigBed ; done

# retrieve the bed files related to H3K27ac stomach
grep H3K27ac metadata.tsv | grep stomach | grep GRCh38| grep bigBed_narrowPeak | grep pseudoreplicated_peaks | awk 'BEGIN{OFS="\t"}{print $1, $11, $23 }' | sort -k2,2 -k1,1r  | sort -k2,2 -u | awk 'BEGIN{OFS="\t"}{print $1 }' | while read filename; do echo "Filename: '$filename'"; echo "Downloading '$filename'"; wget  "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed" -O data/bigBed.files/stomach.H3K27ac.$filename.bigBed ; done

# retrieve the bed files related to H3K4me1  stomach
grep H3K4me1 metadata.tsv | grep stomach | grep GRCh38| grep bigBed_narrowPeak | grep pseudoreplicated_peaks | awk 'BEGIN{OFS="\t"}{print $1, $11, $23 }' | sort -k2,2 -k1,1r  | sort -k2,2 -u | awk 'BEGIN{OFS="\t"}{print $1 }' | while read filename; do echo "Filename: '$filename'"; echo "Downloading '$filename'"; wget  "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed" -O data/bigBed.files/stomach.H3K4me1.$filename.bigBed ; done
```

```Shell
# convert BidBed to bedfiles
mkdir data/bedfiles
cut -f1 analyses/peaks.analysis/all.peaks.txt | while read filename; do bigBedToBed data/bigBed.files/*$filename* ./data/bedfiles/$filename.bed ; done 
```

```Shell
#bedtools intersect  -u -a data/bedfiles/ENCFF844XRN.bed data/bedfiles/ENCFF372FFI.bed -b data/bedfiles/ENCFF977LBD.bed data/bedfiles/ENCFF932GIV.bed > overlap.HK.stomach.txt

cd data/bedfiles/
cat ENCFF844XRN.bed ENCFF372FFI.bed > stomach.H3K4me1.bed
cat ENCFF977LBD.bed ENCFF932GIV.bed > stomach.H3K27ac.bed
cat ENCFF487CDU.bed ENCFF724ZOF.bed > sigmoid_colon.H3K4me1.bed
cat ENCFF872UHN.bed ENCFF683OKQ.bed > sigmoid_colon.H3K27ac.bed

bedtools intersect -a data/bedfiles/stomach.H3K4me1.bed -b data/bedfiles/stomach.H3K27ac.bed > analyses/overlaps.stomach.txt
bedtools intersect -a data/bedfiles/sigmoid_colon.H3K4me1.bed -b data/bedfiles/sigmoid_colon.H3K27ac.bed > analyses/overlaps.sigmoid_colon.txt

```

```Shell
# 174192
wc -l analyses/overlaps.stomach.txt
# 230940
wc -l analyses/overlaps.sigmoid_colon.txt
```


# Question 3

Task 3: Focus on regulatory elements that are located on chromosome 1 (hint: to parse a file based on the value of a specific column, have a look at what we did [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.1.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-how-to-navigate-the-portal-and-run-the-chipnf-pipeline#22-how-to-parse-the-metadata-file-to-retrieve-data-of-a-specific-experiment)), and generate a file regulatory.elements.starts.tsv that contains the name of the regulatory region (i.e. the name of the original ATAC-seq peak) and the start (5') coordinate of the region.

```Shell

bedtools intersect -a analyses/overlaps.stomach.txt  -b ../ATAC-seq/analyses/peaks.analysis/genes.with.peaks.stomach.genebody.bed -u > analyses/peaks.analysis/overlaps.stomach.genebody.txt

bedtools intersect -a analyses/overlaps.sigmoid_colon.txt  -b ../ATAC-seq/analyses/peaks.analysis/genes.with.peaks.sigmoid_colon.genebody.bed -u > analyses/peaks.analysis/overlaps.sigmoid_colon.genebody.txt

#grep chr1 overlaps.stomach.genebody.txt | awk '{ print $4, $2 }' > regulatory.elements.starts.stomach.tsv
#grep chr1 overlaps.sigmoid_colon.genebody.txt | awk '{ print $4, $2 }' > regulatory.elements.starts.sigmoid_colon.tsv

grep chr1  ./analyses/peaks.analysis/overlaps.stomach.genebody.txt | awk '{ print $4, $2 }' > regulatory.elements.starts.stomach.tsv
grep chr1 ./analyses/peaks.analysis/overlaps.sigmoid_colon.genebody.txt | awk '{ print $4, $2 }' > regulatory.elements.starts.sigmoid_colon.tsv

```

# Question 4

    Task 4: Focus on protein-coding genes located on chromosome 1. From the BED file of gene body coordinates that you generated [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.2.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-downstream-analyses#22-prepare-a-bed-file-with-gene-body-coordinates-of-protein-coding-genes), prepare a tab-separated file called gene.starts.tsv which will store the name of the gene in the first column, and the start coordinate of the gene on the second column (REMEMBER: for genes located on the minus strand, the start coordinate will be at the 3'). Use the command below as a starting point:

awk 'BEGIN{FS=OFS="\t"}{if ($6=="+"){start=$2} else {start=$3}; print $4, start}'

```Shell

awk '$1=="chr1"' ../ATAC-seq/annotation/gencode.v24.protein.coding.gene.body.bed | awk 'BEGIN{FS=OFS="\t"}{if ($6=="+"){start=$2} else {start=$3}; print $4, start}' >
gene.starts.tsv
```


# Question 5

    Task 5: Download or copy [this python script](https://public-docs.crg.es/rguigo/Data/bborsari/UVIC/epigenomics_course/get.distance.py) inside the epigenomics_uvic/bin folder. Have a look at the help page of this script to understand how it works:

python ../bin/get.distance.py -h

This script takes as input two distinct arguments: 1) --input corresponds to the file gene.starts.tsv (i.e. the file you generated in Task #4); 2) --start corresponds to the 5' coordinate of a regulatory element. Complete the python script so that for a given coordinate --start the script returns the closest gene, the start of the gene and the distance of the regulatory element.

To make sure your script is working fine, run the following command:

python ../bin/get.distance.py --input gene.starts.tsv --start 980000

You should be getting this result:

ENSG00000187642.9	982093 2093

```Shell

wget -P ../bin/ https://public-docs.crg.es/rguigo/Data/bborsari/UVIC/epigenomics_course/get.distance.py
python ../bin/get.distance.py --input gene.starts.tsv --start 980000

```

# Question 6

    Task 6. For each regulatory element contained in the file regulatory.elements.starts.tsv, retrieve the closest gene and the distance to the closest gene using the python script you created above. Use the command below as a starting point:

cat regulatory.elements.starts.tsv | while read element start; do 
   python ../bin/get.distance.py ... # to be completed by you; 
done > regulatoryElements.genes.distances.tsv

```Shell

cat regulatory.elements.starts.tsv | while read element start; do 
   python ../bin/get.distance.py --input gene.starts.tsv --start $start
done > regulatoryElements.genes.distances.stomach.tsv

cat regulatory.elements.starts.stomach.tsv | while read element start; do     python ../bin/get.distance.py --input gene.starts.tsv --start $start; done > regulatoryElements.genes.distances.stomach.tsv

cat regulatory.elements.starts.sigmoid_colon.tsv | while read element start; do     python ../bin/get.distance.py --input gene.starts.tsv --start $start; done > regulatoryElements.genes.distances.sigmoid_colon.tsv
```


# Question 7

Task 7: Use R to compute the mean and the median of the distances stored in regulatoryElements.genes.distances.tsv.

```Shell
cat >> q6.R << 'EOF'

library(data.table)

path <- "/epigenomics_uvic/regulatory_elements/"

sigmoid.file <- "regulatoryElements.genes.distances.sigmoid_colon.tsv"
stoma.file <- "regulatoryElements.genes.distances.stomach.tsv"

sigmoid.file <- paste0(path, sigmoid.file)
stoma.file <- paste0(path, stoma.file)

sigmoid.dt <- fread(sigmoid.file)
stoma.dt <- fread(stoma.file)

colnames(sigmoid.dt) <- c("Gene", "Start", "Distance")
colnames(stoma.dt) <- c("Gene", "Start", "Distance")

print(paste0("mean sigmoid colon distance: ", round(mean(sigmoid.dt$Distance), 0)))
print(paste0("mean stomach distance: ", round(mean(stoma.dt$Distance), 0)))



EOF

R
install.package("data.table")

root@22e7061bc880:/epigenomics_uvic/regulatory_elements# Rscript q6.R
```


[1] "mean sigmoid colon distance: 141916"
[1] "mean stomach distance: 140630"
