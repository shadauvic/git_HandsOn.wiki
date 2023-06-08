Tasks

# Question 1

Move to folder ATAC-seq, and create folders to store bigBed data files and peaks analyses files. Make sure the files are organized in a consistent way as done for ChIP-seq.

# Question 2

Retrieve from a newly generated metadata file ATAC-seq peaks (bigBed narrow, pseudoreplicated peaks, assembly GRCh38) for stomach and sigmoid_colon for the same donor used in the previous sections. Hint: have a look at what we did [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.1.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-how-to-navigate-the-portal-and-run-the-chipnf-pipeline#2-how-to-find-experiments-and-programmatically-download-files-from-the-encode-portal-). Make sure your md5sum values coincide with the ones provided by ENCODE.

IMPORTANT: if you are running your analyses on a Mac, exit the Docker container to download the metadata file. Re-enter the container right after to perform the rest of the analyses.

# Question 3

For each tissue, run an intersection analysis using BEDTools: report 1) the number of peaks that intersect promoter regions, 2) the number of peaks that fall outside gene coordinates (whole gene body, not just the promoter regions). Hint: have a look at what we did [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.2.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-downstream-analyses#51-genes-with-peaks-of-h3k4me3-in-each-tissue) and [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.2.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-downstream-analyses#22-prepare-a-bed-file-with-gene-body-coordinates-of-protein-coding-genes).