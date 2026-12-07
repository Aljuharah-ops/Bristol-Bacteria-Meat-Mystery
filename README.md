# Bristol-Bacteria-Meat-Mystery
## Overview

This repository contains the code and files I used to investigate a simulated food poisoning outbreak in Bristol. I analysed 100 DNA sequences from bacterial isolates collected from eight food outlets, using sequence clustering, ORF prediction, BLASTP searches, multiple sequence alignment and phylogenetic analysis, in order to identify the bacteria present and the outlets that may be implicated.
## Software

- Bash: data preparation
- Clustal Omega (EMBL-EBI web server): DNA alignment
- R (ape, ggplot2, cluster): distances, PCoA, k-means and silhouette analysis
- Python (Biopython): ORF prediction and translation
- BLASTP (NCBI web): protein and taxonomic identification
- Python and MAFFT (Google Colab): combining and aligning protein sequences
- R (phangorn, treesurgeon): NJ and ML trees, rooting and bootstrap

  ## How to run

1. First, I extracted sequences_by_outlet.zip and ran 01_prepare_data.sh in Bash. This copies the FASTA files from the eight outlet folders into one working folder and adds the outlet name to each header. The output is all_sequences.fasta (100 sequences).

2. Because the sequences had different lengths, I aligned them using Clustal Omega on the EMBL-EBI website (see Manual steps). The output is aligned_sequences.fasta.

3. I then ran clustering_pcoa_kmeans.R in R. This calculates JC69 distances, runs PCoA and k-means (k = 2 to 10, nstart = 25, set.seed(123)), selects the number of clusters using silhouette analysis (k = 5), and saves one representative sequence per cluster in representatives.fasta.

4. Next, I ran the Python notebook in Google Colab. It translates all six reading frames of each representative using the bacterial genetic code (table 11) and keeps the longest ORF without stop codons. The output is proteins.fasta.

5. I searched each protein using BLASTP and downloaded four reference sequences per representative and one outgroup from NCBI (see Manual steps).

6. I combined all sequences in Google Colab and aligned them using MAFFT:

   python combine_sequences.py proteins.fasta refs_*.fasta outgroup.fasta
   mafft --auto combined_for_alignment.fasta > aligned.fasta

7. Finally, I ran phylogeny.R in R. This builds an NJ tree with LG distances, roots it with the E. coli outgroup, estimates an ML tree (LG model, NNI) and calculates support from 100 bootstrap replicates.

8. ## Manual steps

### 1. DNA alignment (Clustal Omega)
I uploaded all_sequences.fasta to Clustal Omega on the EMBL-EBI website (https://www.ebi.ac.uk/jdispatcher/msa/clustalo). I selected DNA as the sequence type, kept the default settings and chose FASTA as the output format. I saved the result as aligned_sequences.fasta. Date: 25 November 2026.

### 2. BLASTP and reference selection (NCBI)
I searched each protein in proteins.fasta one at a time using BLASTP on the NCBI website (https://blast.ncbi.nlm.nih.gov/), against the non-redundant protein database (nr) with default settings. For outlet_02_seq053 and outlet_08_seq092, all the top hits came from one genus, so I increased the maximum number of target sequences to 500 to find more distant relatives. Date: 6-7 December 2026.

For each representative, I chose four references covering increasing taxonomic distance (same species, same genus, then a different genus or family). I preferred RefSeq (WP_) or Swiss-Prot records with 100% query coverage, and I avoided hits labelled partial, uncultured, sp. or MULTISPECIES. The only exception was WP_000918667.1, which is labelled MULTISPECIES. I checked its Identical Protein Group (https://www.ncbi.nlm.nih.gov/ipg/?term=WP_000918667.1) and confirmed that it includes Staphylococcus aureus.

Selected references:
- outlet_05_seq033: Micrococcus luteus WP_012751038.1, Micrococcus endophyticus WP_184169854.1, Citricoccus nitrophenolicus WP_345360685.1, Cellulosimicrobium funkei NUL49138.1
- outlet_05_seq074: Brachybacterium alimentarium WP_114328543.1, Brachybacterium tyrofermentans WP_193116781.1, Dermabacter hominis WP_279064975.1, Devriesea agamarum WP_058235310.1
- outlet_02_seq053: Bifidobacterium longum WP_013582405.1, Bifidobacterium breve WP_251868742.1, Bifidobacterium adolescentis WP_479854794.1, Gardnerella vaginalis WP_014554378.1
- outlet_02_seq077: Staphylococcus aureus WP_000918667.1, Staphylococcus argenteus WP_031787941.1, Staphylococcus simiae WP_207517863.1, Staphylococcus epidermidis WP_002498824.1
- outlet_08_seq092: Lactiplantibacillus plantarum Q88XZ3.2, Lactiplantibacillus pentosus WP_260210480.1, Lactiplantibacillus herbarum WP_047999171.1, Levilactobacillus brevis WP_042521116.1
- Outgroup: Escherichia coli K-12 P0A8V2

### 3. Downloading the sequences (NCBI Protein)
I searched the four accession numbers for each representative together on NCBI Protein (for example: WP_012751038.1 OR WP_184169854.1 OR ...), then used Send to > File > FASTA. I saved each file as refs_<representative>.fasta, and the outgroup as outgroup.fasta. Some files were saved with a .fasta.txt extension, so I renamed them in Colab before combining:

   for f in refs_*.fasta.txt; do mv "$f" "${f%.txt}"; done

### 4. Correcting two labels
After combining the sequences, I corrected two labels in Colab: the S. aureus record (labelled MULTISPECIES) and the outgroup (whose header had no organism name):

   sed -i 's/^>Staphylococcus_WP_000918667.1/>Staphylococcus_aureus_WP_000918667.1/; s/^>OG_Unknown_P0A8V2.1/>OG_Escherichia_coli_P0A8V2.1/' combined_for_alignment.fasta

   ## Reflection

I chose the JC69 model to calculate DNA distances because it was used in the practical sessions and is suitable for separating clearly different groups. Before calculating distances, I aligned the sequences with Clustal Omega, because they had different lengths and distances can only be calculated between aligned positions.

K-means requires the number of clusters to be chosen in advance, so I used silhouette analysis to make this choice more objective. Five clusters had the highest mean silhouette width (0.81), and the five groups were also clearly separated in the PCoA plot, which supported this choice. For each cluster, I selected the sequence with the lowest mean distance to the other members, because it is the most central and typical sequence of its group.

For ORF prediction, I used the bacterial genetic code (table 11) because the samples were bacterial. I translated all six reading frames and kept the longest fragment without stop codons, because the correct frame of a coding region should not contain internal stop codons. Each ORF covered almost the whole sequence, which made me more confident in this choice. However, none of the proteins started with methionine, which suggests that the sequenced region is only part of the gene.

When selecting references from BLASTP, I preferred curated RefSeq and Swiss-Prot records, because some database records were clearly misannotated. For example, some Enterococcus, Listeria and Chlamydia records had unexpectedly high identity to my sequences, so I excluded them. I chose references at increasing taxonomic distance, so that the tree would show at which level each representative grouped. I chose E. coli as the outgroup because it belongs to a different phylum from all my sequences, but RpoB is conserved enough to align it reliably.

I used MAFFT with the --auto option because it is fast and chooses a suitable strategy for a small dataset. For the phylogeny, I followed the code from the practical sessions, but I had to adapt it because my data were proteins rather than DNA. The JC and HKY models are only for DNA, so I used the LG model for amino acids. I used maximum likelihood because it uses the full alignment rather than only pairwise distances, and I used 100 bootstrap replicates to measure support. The NJ and ML trees gave the same groupings, which increased my confidence in the results.

The main limitation is that RpoB could not clearly separate S. aureus from closely related species such as S. argenteus, and I did not test for enterotoxin genes.

## Use of AI
I used Claude during this project for the following purposes:
To explain concepts, functions and error messages in R, Python and Bash.
To help identify and fix coding errors, such as missing commas, extra spaces, incorrect brackets, and incorrect file names or paths, particularly when the code appeared correct but did not run.
To correct spelling and grammar mistakes in my writing.
To suggest a structure for the report and README.
To conduct initial research on bacterial taxa, including selecting E. coli as the outgroup, which I then verified through further reading and additional references.
