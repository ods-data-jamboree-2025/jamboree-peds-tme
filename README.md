# jamboree-peds-tme  
Github repository for data analysis to characterize the tumor immune microenvironment in pediatric cancer. As a part of the 2025 Jamboree.  

## Team Project: Immune characterization of pediatric soft tissue sarcoma
### Team Lead: Sapna Oberoi  
### Team Members:  
<img width="503" height="340" alt="image" src="https://github.com/user-attachments/assets/cc3fe7fa-8eec-475a-88ea-70421143635a" />  

## Project Rationale and Approaches  
**Specific problem(s) to solve**: To immune characterize pediatric soft tissue sarcomas   
**Unmet needs to address**: Limited data on the on the immune characterization of pediatric STS   
**Approaches**:  
Bulk RNAseq  
H&E images  

<img width="481" height="277" alt="image" src="https://github.com/user-attachments/assets/990ee67d-7892-4c8e-ad71-5d590f16aa8b" />  

## Project Workflow  
<img width="720" height="344" alt="image" src="https://github.com/user-attachments/assets/6944d6b9-3440-492c-9e5d-4f4e9961f27d" />

## Cohort Build
**Dataset**: Childhood Cancer Data Initiative (CCDI): Molecular Characterization Initiative (phs002790.v9.p3)
**Total sample number**: 323  
**Total participant number**: 323  
**Tumor**: 323  
**Fastq file**: 646  
**Participant with imaging**: 294  
<img width="441" height="256" alt="image" src="https://github.com/user-attachments/assets/c66824c8-e9bd-4374-97c5-5f90a5aa067e" />  

## Primary analysis for 48 Peds STS sample
**1. Bulk RNASeq primary analysis  **
CCBR/RENEE pipeline
https://github.com/CCBR/RENEE

**2. QC, Normalization, PCA** 
Done in R  

<img width="720" height="432" alt="image" src="https://github.com/user-attachments/assets/78ebd9d6-c270-4c32-845d-af1fc7a0125f" />

**3. Deconvolution analysis**  
CIBERSORT (https://cibersortx.stanford.edu/)  
ESTIMATE (https://bioinformatics.mdanderson.org/estimate/)  
MCPcounter (https://github.com/ebecht/MCPcounter)  
xCell (https://github.com/dviraran/xCell)   
quanTIseq (https://github.com/icbi-lab/quanTIseq)   

**4. Gene signature analysis with custom signatures from Llosa lab**
ssGSEA
GSVA 

## ssGSEA based clustering  
Ran ssGSEA for a set of custom gene signatures.   

Found 3 major sets of gene signatures: Metabolism related. Inflammatory. Immunosuppressive.   
Found 4 clusters of samples.  

<img width="567" height="589" alt="image" src="https://github.com/user-attachments/assets/c89cbe90-89bb-457c-ae2a-5b4970c6d494" />  

<img width="537" height="225" alt="image" src="https://github.com/user-attachments/assets/e8bea221-a002-49b0-b4a3-a87fadb3219a" />  

## Gene expression in clusters  
Cluster 3 and 4 appear to be the samples which could be most amenable to ICB – high expression of checkpoints as well as TLS related genes.   
<img width="568" height="572" alt="image" src="https://github.com/user-attachments/assets/691640d7-0a8c-456f-89c6-262ef87d65d4" />


## TLS / Lymphoid aggregate picture
<img width="808" height="311" alt="image" src="https://github.com/user-attachments/assets/710e676b-6dce-44bd-9933-8da56a00b5cf" /> 

## Summary, Challenges, and Opportunities
**Summary**  
Through a new Jamboree collaboration, we’ve developed a comprehensive approach to immune profile pediatric STS’s  

**Challenges**  
Institutional roadblocks to dbGap access   
Accurate integrated diagnosis is essential   
Small data set to start   
Inconsistent quality in tissue images due to differences in tissue processing; fresh frozen is optimized for nucleic acids but not morphologic studies.  
Only 20% of samples had additional slides to request  

**Opportunities**  
This could be the basis of future proposals  
Translational implications leading to clinical trials  















