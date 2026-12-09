# Implementation plan

## Question chosen before analysis

I selected HCM because my master's work uses engineered heart tissue to study the effects of afterload. During planning, I compared a fibrosis-marker project with a calcium-cycling project and narrowed the latter to a primary gene and two primary comparisons. My feasbility review describes my hypothesis that ATP2A2 would be lower in both the engineered one-copy disruption and HCM patient hearts. RYR2, PLN, and an exploratory two-copy disruption were also specified.

## Workflow and reasons for the choices

1. Use only public expression data and public sample metadata from GSE224129 and GSE141910. This keeps the work reproducible within the course storage limit.
2. Start with the deposited genotype and diagnosis labels. Match by GEO accession and verify each patient expression file against its sample title. Include the isogenic WT, one-copy and two-copy engineered samples and the HCM and donor groups. Check age and sex before fitting the human model.
3. Inspect the expression units before fitting a model. Use NCBI-generated raw counts for the engineered study so library composition can be normalized using edgeR TMM and the mean–variance relationship estimated by limma-voom. The human deposited values are already log₂ transformed and SVA/voom processed. Analyze that matrix directly using limma-trend. The original feasibility review specified separate limma models on log-scale expression and left the count source and normalization details open.
4. Check sample counts, finite values and annotated gene identifiers. Plot principal components within each study and retain all eligible samples if there is no documented reason for exclusion. Fit the engineered model by genotype. Fit the human model by diagnosis with continuous age and recorded sex as covariates.
5. Estimate each gene's log₂ fold change relative to its own study control with an individual 95% interval. Use Benjamini–Hochberg over the nine displayed P values. Evaluate directional agreement for the one-copy and patient *ATP2A2* estimates. Treat differences in the sizes of the two edited-group effects as descriptive because both use the same WT group.
6. Rebuild the main figure from the model output, record package versions and write the report. Interpret the small engineered sample size, different disease stages, unknown patient genotypes and use of bulk RNA. Protein function and afterload response would require other measurements.

## Authorship and verification

I selected the biological question and defined the primary and secondary comparisons based on my interest in hypertrophic cardiomyopathy and my master’s research on engineered heart tissue. I used AI to help narrow the project scope, discuss possible analysis approaches, and troubleshoot coding errors. I wrote the analysis code and report, evaluated the suggestions provided by AI, and made the final decisions about the workflow and interpretation. The accompanying project conversation history documents the planning questions, troubleshooting exchanges, and suggestions considered during development. I have run the complete pipeline in CoCalc and inspected the sample assignments, model specifications, numerical outputs, and figures. I have checked that the report agrees with the saved results and that the biological interpretation is supported by the cited sources.
