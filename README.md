# Comparative Bioinformatics Analysis of Cytochrome-c Across 10 Species

## 1. Project Overview

This project focuses on the comparative bioinformatics analysis of Cytochrome-c protein sequences across 10 different species to investigate evolutionary conservation, sequence variation and phylogenetic relationships.

The analysis was performed using Python, Biopython and established bioinformatics tools. Multiple sequence alignment, conservation analysis, pairwise sequence identity and phylogenetic analysis were carried out to understand similarities and differences among the selected species.

## 2. Project Objectives

- Retrieve and verify Cytochrome-c protein sequences from biological databases.
- Perform protein sequence quality checking and validation.
- Analyse basic protein properties.
- Identify homologous sequences using BLASTp.
- Perform Multiple Sequence Alignment (MSA).
- Identify conserved and variable amino acid positions.
- Calculate pairwise sequence identity between species.
- Construct a phylogenetic tree.
- Evaluate phylogenetic tree reliability using bootstrap analysis.
- Generate scientific reports and graphical visualizations.

## 3. Species Analysed

The study includes Cytochrome-c protein sequences from the following 10 species:

1. Chicken
2. Chimpanzee
3. Cow
4. Frog
5. Fruit Fly
6. Human
7. Mouse
8. Rat
9. Yeast
10. Zebrafish

## 4. Tools and Technologies Used

| Tool / Technology | Purpose |
|---|---|
| Python | Computational analysis |
| Biopython | Biological sequence processing |
| NCBI Protein Database | Protein sequence retrieval |
| NCBI BLASTp | Protein sequence similarity search |
| Clustal Omega | Multiple Sequence Alignment |
| Pandas | Data processing and tabulation |
| Matplotlib | Graph generation and visualization |
| NumPy | Numerical analysis |
| Visual Studio Code | Python development |
| GitHub | Version control and project hosting |

## 5. Methodology

The project was carried out through the following stages:

### Step 1: Sequence Retrieval and Verification
- Retrieved 10 Cytochrome-c protein sequences.
- Verified protein accession numbers.
- Checked FASTA formatting and sequence integrity.

### Step 2: Protein Property Analysis
- Analysed basic protein sequence properties.
- Generated a protein properties dataset.

### Step 3: BLASTp Analysis
- Performed protein sequence similarity searches using NCBI BLASTp.
- Examined homologous protein sequences.
- Saved BLASTp results for further analysis.

### Step 4: Multiple Sequence Alignment
- Aligned the 10 protein sequences using Clustal Omega.
- Generated a multiple sequence alignment file.

### Step 5: Conservation Analysis
- Identified conserved and variable amino acid positions.
- Calculated percentage conservation.
- Generated a consensus sequence and conservation visualization.

### Step 6: Pairwise Identity Analysis
- Calculated pairwise sequence identity between species.
- Generated a pairwise identity matrix.
- Visualized sequence similarities using a heatmap.

### Step 7: Phylogenetic Analysis
- Constructed a phylogenetic tree based on sequence comparisons.
- Generated a tree in Newick format.
- Created phylogenetic tree visualizations.

### Step 8: Bootstrap Analysis
- Performed bootstrap analysis to evaluate phylogenetic tree reliability.
- Generated bootstrap-supported phylogenetic tree outputs.

### Step 9: Scientific Report Generation
- Compiled the analysis results.
- Generated graphical representations.
- Prepared a scientific project report.

## 6. Key Findings

- Human and chimpanzee Cytochrome-c sequences showed identical aligned sequences in the analysed dataset.
- Mouse and rat Cytochrome-c sequences also showed identical aligned sequences.
- Yeast exhibited greater sequence divergence compared with the other analysed species.
- Multiple sequence alignment revealed conserved and variable regions across the selected species.
- Pairwise sequence identity and phylogenetic analysis provided insights into evolutionary relationships.

## 7. Project Structure

```text
Cytochrome-C-Bioinformatics/
│
├── data/
│   ├── processed_sequences/
│   └── raw_sequences/
│
├── figures/
│   ├── bootstrap_tree.png
│   ├── msa_conservation.png
│   ├── pairwise_identity_heatmap.png
│   └── phylogenetic_tree.png
│
├── reports/
│   └── Cytochrome_C_Bioinformatics_Report.docx
│
├── results/
│   ├── blastp/
│   ├── msa/
│   ├── accession_verification.csv
│   ├── bootstrap_tree.nwk
│   ├── phylogenetic_tree.nwk
│   └── protein_properties.csv
│
├── scripts/
│   ├── alignment_quality.py
│   ├── analyze_msa.py
│   ├── analyze_sequences.py
│   ├── bootstrap_analysis.py
│   ├── check_combined.py
│   ├── check_missing_species.py
│   ├── check_sequence_quality.py
│   ├── combine_sequences.py
│   ├── download_sequences.py
│   ├── generate_report.py
│   ├── msa_analysis.py
│   ├── phylogenetic_tree.py
│   ├── plot_conservation.py
│   ├── plot_pairwise_identity.py
│   ├── test_installation.py
│   ├── validate_sequences.py
│   └── verify_accessions.py
│
└── README.md
```

## 8. Project Outcomes

- Successfully retrieved and verified 10 Cytochrome-c protein sequences.
- Completed protein property analysis.
- Performed BLASTp similarity analysis.
- Generated multiple sequence alignment.
- Completed conservation and pairwise identity analysis.
- Constructed a phylogenetic tree.
- Performed bootstrap analysis.
- Generated a scientific report and graphical visualizations.

## 9. Future Scope

- Extend the comparative analysis to additional species.
- Investigate the relationship between protein sequence variation and structural changes.
- Perform three-dimensional protein structure comparisons.
- Explore functional implications of conserved amino acid residues.
- Apply advanced computational approaches for evolutionary and protein analysis.

## 10. Conclusion

This project demonstrates the application of bioinformatics tools and computational methods in comparative protein sequence analysis. The study of Cytochrome-c across 10 species provided insights into sequence conservation, evolutionary variation and phylogenetic relationships.

The project also provided practical experience in biological database retrieval, Python programming, sequence alignment, statistical analysis and scientific data visualization.

## 11. Author

**Name:** M. Vishal

**Institution:** Rajalakshmi Engineering College

**Department:** Biotechnology

---

*Academic Project – Comparative Protein Sequence and Evolutionary Analysis using Bioinformatics.*