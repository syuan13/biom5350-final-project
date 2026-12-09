1. Refining biological question

Shirley

My master’s thesis uses engineered heart tissues to study how hypertrophic cardiomyopathy responds to afterload. For this class I want to use public data and do something related to calcium cycling, because I’m interested in how the heart relaxes. I found GSE224129, where researchers used CRISPR to disrupt MYBPC3, and GSE141910, which has human left ventricular samples from HCM patients and non-failing donors. Can I use these together? What question could I actually answer?

ChatGPT

Yes. I’d start with what you want to learn about your model. If a calcium-cycling gene changes in a patient’s heart, would you see the same direction of change in engineered tissue carrying an HCM-related mutation? That gives each dataset a different role and gives you a reason to analyze them together.

A focused primary question would be “Does ATP2A2 expression change in the same direction in engineered tissues with one disrupted MYBPC3 copy and in hearts from patients with HCM?” ATP2A2 encodes the SERCA2 pump, whose cardiac isoform helps return calcium to storage as the muscle relaxes.

You would estimate two effects. In the engineered study, compare one-copy disruption with its genetically matched wild type. In the human study, compare HCM hearts with non-failing donor hearts. Then compare the signs of the two estimates. A direct comparison between engineered samples and patient hearts would also pick up differences in tissue maturity, cell composition and laboratory processing. Your thesis explains why this question interests you. Testing an effect of afterload itself would require data collected under different loading conditions.

2. Deciding what belongs in scope

Shirley

The class examples compare whole datasets. Is ATP2A2 too narrow? I also want to include RYR2 and PLN, and the engineered study has tissues with both copies of MYBPC3 disrupted. Would adding DCM or more genes make the project stronger?

ChatGPT

I’d keep the two datasets and give the reader one primary result to look for. A project with three genes can still involve a full computational analysis. You have to match sample identifiers, check expression units, inspect sample quality and fit separate models before you can interpret even the first point on the figure.

Use ATP2A2 for the main question. Your proposal cites previous work reporting lower ATP2A2 in MYBPC3-related HCM, which gives you a reason to predict a decrease in both studies. RYR2 gives you a marker of calcium release, and PLN encodes a regulator of the SERCA2 pump. Those two genes help you ask whether the ATP2A2 pattern extends to related parts of calcium cycling.

I would also keep the two-copy group as a secondary comparison. Show its effect relative to wild type for each gene. With four samples per engineered genotype, describe whether the estimate is larger or smaller. Claiming a difference between one-copy and two-copy disruption would require testing them directly. DCM would introduce a second disease question and take space away from interpreting the comparison you care about.

3. Turning the scope into an R workflow

Shirley

What would I actually download and do in R? Since both datasets are RNA-seq, could I take log2 of both files and pull out my three genes first?

ChatGPT

Check what a number in each file means before transforming it. For the engineered study, the project uses NCBI’s gene-count matrix. Its columns are the 12 GEO sample accessions. Use edgeR to filter weakly expressed genes and normalize for library composition, then use limma-voom to model genotype. The MAGNet files contain expression values that the submitters already transformed onto a log₂ scale. Use those values directly and fit the HCM-versus-donor model with age and sex as covariates. Applying a second logarithm would change the meaning of the estimated difference.

Keep all retained genes through model fitting. The other genes help estimate the expression-dependent variability and stabilize the uncertainty estimates. You can still decide in advance that only ATP2A2, RYR2 and PLN will appear in your main analysis. Before interpreting the fits, review sample counts and a PCA plot within each study.

Your figure can then show three rows per gene: one-copy versus wild type, HCM versus donor, and two-copy versus wild type. Plot the log₂ fold change and a 95% confidence interval. Use a vertical line at zero so the reader can see immediately whether the two primary ATP2A2 estimates point in the same direction.

4. R says the expression data and design have different dimensions

Shirley

For the engineered tissues, I kept WT and HET in my design because those are the groups in my primary question. When I try lmFit(v, short_design), I get this message. What dimension is it talking about?

two_groups <- droplevels(subset(eht, group %in% c("WT", "HET")))
short_design <- model.matrix(~ group, data = two_groups)
lmFit(v, short_design)

row dimension of design doesn't match column dimension of data object

ChatGPT

A column in the expression matrix represents one tissue sample. A row in the design matrix tells limma which group that sample belongs to. Look at those two dimensions first, before changing the expression data.

c(expression_samples = ncol(v$E), design_rows = nrow(short_design))
table(eht$group)

In this example the output is 12 expression columns and 8 design rows. The original metadata, eht, contains four WT, four HET and four HOM samples. Filtering only the metadata removed the four HOM labels while leaving their expression measurements in v.

Since your figure includes HOM versus WT too, keep all 12 samples in one genotype model. Match the metadata to the expression columns by GEO accession, set WT as the reference, then fit the model.

stopifnot(!anyDuplicated(eht$gsm), !anyDuplicated(colnames(v$E)),
          setequal(eht$gsm, colnames(v$E)))
eht <- eht[match(colnames(v$E), eht$gsm), , drop = FALSE]
eht$group <- relevel(eht$group, ref = "WT")
design_eht <- model.matrix(~ group, data = eht)
stopifnot(identical(colnames(v$E), eht$gsm))
fit_eht <- eBayes(lmFit(v, design_eht))

The groupHET coefficient now answers your primary question. Keeping the HOM samples in the model also gives you groupHOM for the secondary comparison. The identifier check matters because two tables can have the right dimensions while listing their samples in different orders.

5. The human model loses its donor group

Shirley

For the heart samples, I filtered the diagnosis column to "Donor" and "Hypertrophic cardiomyopathy (HCM)". When I try to build the design with group, age and sex, R says this. Is it because there are fewer HCM patients than donors?

wrong <- subset(heart_all,
                etiology %in% c("Donor", "Hypertrophic cardiomyopathy (HCM)"))
wrong$group <- factor(wrong$etiology)
model.matrix(~ group + age + sex, data = wrong)

contrasts can be applied only to factors with 2 or more levels

ChatGPT

Unequal group sizes are fine. You can fit a model with 28 HCM hearts and 166 donors. This message means that at least one categorical predictor has only one observed category in the data you passed to model.matrix(). Here I’d check the diagnosis labels first, since the error appeared after that filter.

table(heart_all$etiology, useNA = "ifany")

The deposited donor label is Non-Failing Donor. Filtering the original column for "Donor" finds zero matches, so the example filter retained the 28 HCM samples alone. Go back to the original metadata, select both exact labels, and give them short names for the model.

lookup <- c("Non-Failing Donor" = "Donor",
            "Hypertrophic cardiomyopathy (HCM)" = "HCM")
hearts <- heart_all[heart_all$etiology %in% names(lookup), ]
hearts$group <- factor(unname(lookup[hearts$etiology]),
                       levels = c("Donor", "HCM"))
hearts$age <- as.numeric(hearts$age)
hearts$sex <- factor(hearts$sex)

table(hearts$group)  # Donor 166, HCM 28
stopifnot(all(complete.cases(hearts[, c("group", "age", "sex")])))
design_hearts <- model.matrix(~ group + age + sex, data = hearts)

Once the expression profiles are assembled, also check identical(colnames(expr), hearts$gsm). That confirms the 194 expression columns correspond to these same 194 people in the same order. Setting donor as the reference makes a negative groupHCM coefficient mean lower expression in HCM hearts.

6. Looking up ATP2A2 gives another error

Shirley

I’m trying to get the engineered-tissue result with fit_eht$coefficients["ATP2A2", "groupHET"], and now I get subscript out of bounds. Does that mean ATP2A2 got filtered out?

ChatGPT

It could mean that a gene was filtered, but that message alone does not tell you. You gave R two labels, one for a row and one for a column. Check what each dimension is actually called.

head(rownames(fit_eht$coefficients))
colnames(fit_eht$coefficients)

The columns include groupHET, so that part is fine. The rows have numeric-looking names because the NCBI matrix uses gene identifiers. The string "ATP2A2" is absent even though the gene itself is present. The project’s mapping file gives its NCBI Gene ID as "488" and its human-heart Ensembl ID as "ENSG00000174437".

ids <- read.delim("data/genes.tsv", colClasses = "character")
atp <- ids[ids$gene == "ATP2A2", , drop = FALSE]
stopifnot(nrow(atp) == 1,
          atp$NCBI_GeneID %in% rownames(fit_eht$coefficients),
          atp$Ensembl_gene_id %in% rownames(fit_hearts$coefficients))

fit_eht$coefficients[atp$NCBI_GeneID, "groupHET"]
fit_hearts$coefficients[atp$Ensembl_gene_id, "groupHCM"]

Reading the IDs as character strings is important. In R, fit_eht$coefficients["488", ] looks for a row named 488. Using the number 488 instead asks for the 488th row. That second expression might run without an error and quietly return a different gene.

7. Interpreting a result that goes against the hypothesis

Shirley

The two lookups give me about +0.206 for the one-copy model and −0.984 for HCM hearts. I expected ATP2A2 to go down in both. Should I be checking for a sign error? And what does that actually mean for my thesis?

ChatGPT

I would check the sign before interpreting it. Look at levels(eht$group) and levels(hearts$group). The reference groups in this analysis are WT and Donor. The coefficients you extracted are groupHET and groupHCM. With those references, the signs mean exactly what they appear to mean.

On the original scale, a log₂ fold change of +0.206 corresponds to about 15% higher ATP2A2 expression with one copy disrupted. The human estimate of −0.984 corresponds to about 49% lower expression in HCM hearts after adjustment for age and sex. Both individual 95% intervals exclude zero. The result answers your question even though it goes against the prediction.

I’d write the conclusion at the level you tested: “The day-14 one-copy MYBPC3 model did not reproduce the decrease in ATP2A2 RNA observed in advanced HCM hearts.” A broader conclusion about whether the model reproduces HCM would need more evidence. The patient group was selected by diagnosis, and its individual MYBPC3 genotypes are unknown here. For your thesis, the next question would be whether ATP2A2 expression tracks the time it takes calcium to fall after each beat under different afterloads. That would give you a functional measurement to compare with the RNA signal.

8. Checking an apparent contradiction in the table

Shirley

One last thing. For ATP2A2 in the two-copy group, the 95% interval is just above zero, but the adjusted P value is 0.082. Wouldn’t the interval and the P value have to agree? I want to make sure the figure isn’t wrong.

ChatGPT

They agree once you compare quantities calculated on the same basis. That interval is an individual 95% confidence interval for one comparison. Its lower end is about +0.003 and its upper end is +0.236. The corresponding unadjusted two-sided P value is about 0.045, which fits an interval that only just excludes zero.

The table also gives the Benjamini–Hochberg adjusted P value across the nine planned gene-by-comparison tests. That value is about 0.082 for this result. Keep the interval and the adjusted P value, and make the distinction explicit in the caption or methods. You can describe a small positive two-copy estimate while saying it did not meet the 5% false discovery rate criterion. Also, the one-copy and two-copy estimates each use wild type as their reference. Comparing those two P values would not test whether the edited groups differ from each other.

You can check all three ATP2A2 rows directly in the file behind the figure.

effects <- read.csv("outputs/effects.csv")
subset(effects, gene == "ATP2A2",
       select = c(contrast, log2FC, ci_low, ci_high, p, q_BH9))

To try the R examples. In a working copy of the project, run bash run.sh from the repository root to obtain the data and run the analysis. Open an interactive R session in the same folder and run source("scripts/analyze.R") to load the objects used above. Exchanges 4–6 each give a failing call and the commands to diagnose and fix it.

9. Shirley: If I can see genes.tsv in CoCalc, why might R still say it can’t find data/genes.tsv? Does it matter which folder I start R in?

ChatGPT

Yes. The folder R starts in is its working directory. When R sees data/genes.tsv, it looks for a folder named data one level below that directory. CoCalc’s file browser can show the file even when your R session is looking somewhere else.

I’d run these commands in the R console.

getwd()
list.files()
file.exists("data/genes.tsv")

For this project, the correct starting folder contains run.sh, data and scripts. If getwd() shows you are inside this project’s scripts folder, setwd("..") moves up one level. Run file.exists("data/genes.tsv") again. Once it returns TRUE, the same relative path will work when someone clones the repository into a different location.

R documentation · https://stat.ethz.ch/R-manual/R-devel/library/base/html/getwd.html

10. Shirley: If I convert the age column to numeric and suddenly see ages like 1 and 2, what should I check before fitting the patient model?

ChatGPT

I’d inspect the age column in the original metadata with str(heart_all$age). One possible cause is a factor conversion. If a factor has the labels "50" and "57", R can store them internally as 1 and 2. Calling as.numeric() directly on that factor returns those codes. A model can run with the wrong ages, so a successful fit would not catch this mistake.

If you already overwrote hearts$age, recover the labels from heart_all. Match each heart by its GEO sample accession so each person keeps the correct age.

idx <- match(hearts$gsm, heart_all$gsm)
stopifnot(!anyNA(idx))
age_label <- as.character(heart_all$age[idx])
age_years <- as.numeric(age_label)
head(data.frame(age_label, age_years))
stopifnot(all(is.finite(age_years)))
hearts$age <- age_years
tapply(hearts$age, hearts$group, median)

For the 194 samples in this project, the median age should be 57 years for donors and 50 for HCM. If you previously fit the model with incorrect ages, rebuild the design matrix and refit it using the corrected column.

R documentation · https://stat.ethz.ch/R-manual/R-devel/library/base/html/factor.html

11. Shirley: If one wild-type tissue sits far from the other three on the PCA plot, what would I check before deciding whether to leave it out?

ChatGPT

I’d start with the point’s GEO sample ID. Does its deposited genotype say wild type, and does that ID match the expression column used for the plot? Then I’d compare its library size and distribution of normalized expression with the other WT samples. This command shows the WT sample IDs, library sizes and normalization factors.

qc <- read.csv("outputs/engineered_samples.csv")
qc[qc$group == "WT", c("gsm", "raw_library_size", "tmm_factor")]

The four WT libraries here have about 29.7 to 34.4 million assigned counts. That gives you a comparison for sequencing depth. A distant PCA point alone cannot tell you whether the tissue is mislabeled, technically compromised or biologically different.

I’d retain it in the primary analysis unless the quality checks identify a specific problem. To see how much it matters, you could rerun filtering, normalization and model fitting without that tissue as a sensitivity analysis. Compare the ATP2A2 estimates and intervals from both fits. Both engineered contrasts share those four WT controls, so dropping one can affect both. The reported analysis used all four.

12. Shirley: How can the ATP2A2 confidence interval be wider in the human study when it has 194 hearts and the engineered study has only 12 tissues?

ChatGPT

I’d start by counting the groups that actually determine each contrast. The engineered study has four one-copy tissues and four WT tissues for the primary comparison. The remaining four tissues have both copies disrupted. The human comparison has 28 HCM hearts and 166 donors. Adding donors helps, but they cannot substitute for observing more HCM patients.

The interval also reflects how much the measurements vary after the model accounts for its predictors. For ATP2A2, the fitted standard error was 0.055 log₂ units for one-copy versus WT and 0.132 for HCM versus donor. That produced individual 95% intervals of +0.09 to +0.32 and −1.24 to −0.72, respectively. The engineered tissues share one genetic background and culture conditions. Patient hearts can differ in disease history and tissue composition. Those are plausible sources of variation. The intervals themselves do not identify which source contributed most.

Even the wider human interval lies entirely below zero, so it still supports lower expression in HCM hearts.

13. Shirley: Could ATP2A2 look lower in an HCM sample simply because it contains a smaller proportion of cardiomyocytes? Can bulk RNA-seq tell me whether each cardiomyocyte made less ATP2A2 RNA?

ChatGPT

Yes. A bulk sample measures RNA contributed by all the cells in that piece of ventricle. Imagine that each cardiomyocyte expresses the same amount of ATP2A2 in both groups, but cardiomyocytes contribute a smaller share of total RNA in the HCM samples. If the other cells express less ATP2A2 per unit of RNA, the bulk measurement can fall even though expression within cardiomyocytes stayed the same.

For your report, I’d say ATP2A2 expression was lower in bulk left ventricular tissue from HCM hearts. Differences in cell composition, expression within cardiomyocytes, or both could contribute. To investigate the distinction, a follow-up could compare ATP2A2 specifically within cardiomyocytes from HCM and donor hearts using single-nucleus RNA-seq.