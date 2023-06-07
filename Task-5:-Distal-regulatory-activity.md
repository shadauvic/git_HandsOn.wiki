Study distal regulatory activity

From section [4.](https://github.com/bborsari/epigenomics_uvic/wiki/4.-EN%E2%80%90TEx-ATAC%E2%80%90seq-data:-downstream-analyses), you should have obtained a set of ATAC-seq peaks in stomach and sigmoid_colon that lie outside gene coordinates.

We will use these peaks as a starting point to build a catalogue of distal regulatory regions.

    Task 1: Create a folder regulatory_elements inside epigenomics_uvic. This will be the folder where you store all your subsequent results.

    Task 2: Distal regulatory regions are usually found to be flanked by both H3K27ac and H3K4me1. From your starting catalogue of open regions in each tissue, select those that overlap peaks of H3K27ac AND H3K4me1 in the corresponding tissue. You will get a list of candidate distal regulatory elements for each tissue. How many are they?

    Task 3: Focus on regulatory elements that are located on chromosome 1 (hint: to parse a file based on the value of a specific column, have a look at what we did [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.1.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-how-to-navigate-the-portal-and-run-the-chipnf-pipeline#22-how-to-parse-the-metadata-file-to-retrieve-data-of-a-specific-experiment)), and generate a file regulatory.elements.starts.tsv that contains the name of the regulatory region (i.e. the name of the original ATAC-seq peak) and the start (5') coordinate of the region.

    Task 4: Focus on protein-coding genes located on chromosome 1. From the BED file of gene body coordinates that you generated [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.2.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-downstream-analyses#22-prepare-a-bed-file-with-gene-body-coordinates-of-protein-coding-genes), prepare a tab-separated file called gene.starts.tsv which will store the name of the gene in the first column, and the start coordinate of the gene on the second column (REMEMBER: for genes located on the minus strand, the start coordinate will be at the 3'). Use the command below as a starting point:

awk 'BEGIN{FS=OFS="\t"}{if ($6=="+"){start=$2} else {start=$3}; print $4, start}'

    Task 5: Download or copy [this python script](https://public-docs.crg.es/rguigo/Data/bborsari/UVIC/epigenomics_course/get.distance.py) inside the epigenomics_uvic/bin folder. Have a look at the help page of this script to understand how it works:

python ../bin/get.distance.py -h

This script takes as input two distinct arguments: 1) --input corresponds to the file gene.starts.tsv (i.e. the file you generated in Task #4); 2) --start corresponds to the 5' coordinate of a regulatory element. Complete the python script so that for a given coordinate --start the script returns the closest gene, the start of the gene and the distance of the regulatory element.

To make sure your script is working fine, run the following command:

python ../bin/get.distance.py --input gene.starts.tsv --start 980000

You should be getting this result:

ENSG00000187642.9	982093 2093

    Task 6. For each regulatory element contained in the file regulatory.elements.starts.tsv, retrieve the closest gene and the distance to the closest gene using the python script you created above. Use the command below as a starting point:

cat regulatory.elements.starts.tsv | while read element start; do 
   python ../bin/get.distance.py ... # to be completed by you; 
done > regulatoryElements.genes.distances.tsv

    Task 7: Use R to compute the mean and the median of the distances stored in regulatoryElements.genes.distances.tsv.