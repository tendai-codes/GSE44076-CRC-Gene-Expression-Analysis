rm(list = ls())

#### Logistic Regression: Tumor vs Control
library(readxl)
library(pROC)    
library(car)     #VIF = variance inflation factor (multicollinearity check)

data <- read_excel("C:/Users/maria/Desktop/Statistics/GSE44076_colorectal_cancer/GSE44076/GSE44076_normalised.csv.xlsx",
                   skip = 3, col_names = FALSE)
colnames(data) <- c("Patient_ID", "TP53", "KRAS", "MYC", "MMP7", "EPCAM")

#group labels
data$Group <- factor(
  c(rep("Control", 50),
    rep("Normal", 90),
    rep("Tumor", 90)),
  levels = c("Control", "Normal", "Tumor")
)

genes <- c("TP53", "KRAS", "MYC", "MMP7", "EPCAM")


#### 1. Preparing the data
#standard logistic regression.
log_data <- subset(data, Group %in% c("Control", "Tumor"))
log_data <- as.data.frame(log_data)
log_data$Group <- droplevels(log_data$Group)

#Outcome: 0 = Control, 1 = Tumor
log_data$Cancer <- ifelse(log_data$Group == "Tumor", 1, 0)
table(log_data$Group, log_data$Cancer)

#Standardise the genes (mean 0, SD 1) so the odds ratios are comparable:
#each OR = change in odds of cancer for a 1 SD increase in expression
log_data[genes] <- scale(log_data[genes])


#### 2. Logistic regression with all 5 genes
###log(odds of tumor) = b0 + b1·TP53 + b2·KRAS + b3·MYC + b4·MMP7 + b5·EPCAM
model <- glm(Cancer ~ TP53 + KRAS + MYC + MMP7 + EPCAM,
             data = log_data,
             family = binomial)

summary(model)


#Odds ratios with 95% confidence intervals
##Odds = probability of tumor ÷ probability of not tumor. 
##Each coefficient b says how much the log-odds change when that gene goes up by 
##one unit, with the other genes held constant.
or_table <- data.frame(
  OR      = exp(coef(model)),
  Lower   = exp(confint.default(model))[, 1],
  Upper   = exp(confint.default(model))[, 2],
  P_value = summary(model)$coefficients[, 4]
)
or_table <- or_table[-1, ]       #remove intercept
print(round(or_table, 3))


#-> OR>1: upregulation in cancer
#-> OR<1: downregulation in cancer
#-> OR=1: no effect 

#Multicollinearity check (VIF above 5 means genes overlap too much)
#the test is to account for cases where info of genes might overlap. <5 fine
vif(model)


#### 3. Model performance
prob <- predict(model, type = "response")          #predicted probability of tumor
pred <- ifelse(prob > 0.5, 1, 0)

#Confusion matrix and accuracy
conf <- table(Predicted = pred, Actual = log_data$Cancer)
conf
sum(diag(conf)) / sum(conf)                         #accuracy:the share of correct predictions overall.

#Sensitivity and specificity
conf["1", "1"] / sum(conf[, "1"])                   #sensitivity:the share of real tumors correctly identified.
conf["0", "0"] / sum(conf[, "0"])                   #specificity:the share of real controls correctly identified.

#ROC curve and AUC
###ROC: sensitivity against 1 − specificity
###AUC: AUC is the area under it. 0.5 means no better than chance, 
#####0.7–0.8 is acceptable, 0.8–0.9 is good, and above 0.9 is excellent
#####It can be read as the probability that a random tumor gets a higher score than a random control.
roc_obj <- roc(log_data$Cancer, prob)
auc(roc_obj)

plot(roc_obj,
     main = "ROC Curve, Tumor vs Control",
     col = "#58A8A8",
     lwd = 3)


#### 4. One gene at a time (which gene is the best marker alone?)
single <- data.frame(Gene = genes, OR = NA, P_value = NA, AUC = NA)

for (i in seq_along(genes)) {
  
  m <- glm(as.formula(paste("Cancer ~", genes[i])),
           data = log_data, family = binomial)
  
  single$OR[i]      <- exp(coef(m)[2])
  single$P_value[i] <- summary(m)$coefficients[2, 4]
  single$AUC[i]     <- as.numeric(auc(roc(log_data$Cancer,
                                          predict(m, type = "response"),
                                          quiet = TRUE)))
}

#Correct for testing 5 genes
####testing 5 genes gives 5 chances of a false positive. 
####Bonferroni multiplies each p-value by 5, which keeps the overall error rate at 5%.
single$P_adjusted <- p.adjust(single$P_value, method = "bonferroni")

print(round(single[, -1], 4))
single

#Export
write.csv(or_table, "logistic_odds_ratios.csv")
write.csv(single, "logistic_single_gene.csv", row.names = FALSE)


#### 5. Plots
par(mfrow = c(1, 2))

#Odds ratio plot (log scale, line at 1 = no effect)
plot_tab <- or_table

#Replace impossible values and cap extremes so the axis is finite
plot_tab$Lower[!is.finite(plot_tab$Lower)] <- 0.01
plot_tab$Upper[!is.finite(plot_tab$Upper)] <- 1000
plot_tab$OR[!is.finite(plot_tab$OR)]       <- 1000

plot_tab$Lower <- pmax(plot_tab$Lower, 0.01)
plot_tab$Upper <- pmin(plot_tab$Upper, 1000)
plot_tab$OR    <- pmin(pmax(plot_tab$OR, 0.01), 1000)

plot(plot_tab$OR, 1:5,
     log = "x",
     xlim = c(min(plot_tab$Lower), max(plot_tab$Upper)),
     pch = 16, col = "#58A8A8", cex = 1.5,
     yaxt = "n", ylab = "", xlab = "Odds Ratio (log scale)",
     main = "Odds Ratios (per 1 SD)")
segments(plot_tab$Lower, 1:5, plot_tab$Upper, 1:5, col = "#58A8A8", lwd = 2)
axis(2, at = 1:5, labels = rownames(plot_tab), las = 1)
abline(v = 1, lty = 2)


#AUC per gene
barplot(single$AUC,
        names.arg = single$Gene,
        col = "#6EA8FE",
        ylim = c(0, 1),
        ylab = "AUC",
        main = "Single-gene AUC")
abline(h = 0.5, lty = 2)

par(mfrow = c(1, 1))






#### 6. Adjusting for Age and Sex
metadata <- read_excel(
  "C:/Users/maria/Desktop/Statistics/GSE44076_colorectal_cancer/GSE44076/metadata_GSE44076.xlsx")
metadata <- as.data.frame(metadata)

#Matching metadata to gene expression samples (same order as `data`)
idx <- match(data$Patient_ID, metadata$refinebio_accession_code)
sum(is.na(idx))                       #should be 0

data$Age <- metadata$refinebio_age[idx]
data$Sex <- factor(metadata$refinebio_sex[idx])

#Control vs Tumor only, same as before
log_adj <- subset(data, Group %in% c("Control", "Tumor"))
log_adj <- as.data.frame(log_adj)
log_adj$Group  <- droplevels(log_adj$Group)
log_adj$Cancer <- ifelse(log_adj$Group == "Tumor", 1, 0)


#### 6a. Do the groups differ in age and sex?
#Age
aggregate(Age ~ Group, data = log_adj,
          FUN = function(x) round(c(Mean = mean(x), SD = sd(x)), 1))
t.test(Age ~ Group, data = log_adj)

#Sex
sex_table <- table(log_adj$Group, log_adj$Sex)
sex_table
round(prop.table(sex_table, margin = 1) * 100, 1)
chisq.test(sex_table)                 #use fisher.test(sex_table) if counts are small


#### 6b. Preparing variables
log_adj[genes] <- scale(log_adj[genes])     #genes: per 1 SD, as before
log_adj$Age10  <- log_adj$Age / 10          #age: OR per 10 years


#### 6c. Unadjusted vs adjusted model (same samples in both)
model_unadj <- glm(Cancer ~ TP53 + KRAS + MYC + MMP7 + EPCAM,
                   data = log_adj, family = binomial)

model_adj <- glm(Cancer ~ TP53 + KRAS + MYC + MMP7 + EPCAM + Age10 + Sex,
                 data = log_adj, family = binomial)

summary(model_adj)

#Adjusted odds ratios with 95% confidence intervals
or_adj <- data.frame(
  OR      = exp(coef(model_adj)),
  Lower   = exp(confint.default(model_adj))[, 1],
  Upper   = exp(confint.default(model_adj))[, 2],
  P_value = summary(model_adj)$coefficients[, 4]
)
or_adj <- or_adj[-1, ]
print(round(or_adj, 3))

#Did adjusting change the gene effects?
comparison <- data.frame(
  Unadjusted_OR = exp(coef(model_unadj))[genes],
  Adjusted_OR   = exp(coef(model_adj))[genes]
)
comparison$Change_percent <- (comparison$Adjusted_OR - comparison$Unadjusted_OR) /
  comparison$Unadjusted_OR * 100
print(round(comparison, 3))


#Multicollinearity
vif(model_adj)


#### 6d. Performance of the adjusted model
prob_adj <- predict(model_adj, type = "response")
roc_adj  <- roc(log_adj$Cancer, prob_adj)
auc(roc_adj)

pred_adj <- ifelse(prob_adj > 0.5, 1, 0)
conf_adj <- table(Predicted = pred_adj, Actual = log_adj$Cancer)
conf_adj
sum(diag(conf_adj)) / sum(conf_adj)                 #accuracy


#### 6e. One gene at a time, adjusted for age and sex
single_adj <- data.frame(Gene = genes, OR = NA, P_value = NA, AUC = NA)

for (i in seq_along(genes)) {
  
  m <- glm(as.formula(paste("Cancer ~", genes[i], "+ Age10 + Sex")),
           data = log_adj, family = binomial)
  
  single_adj$OR[i]      <- exp(coef(m)[2])
  single_adj$P_value[i] <- summary(m)$coefficients[2, 4]
  single_adj$AUC[i]     <- as.numeric(auc(roc(log_adj$Cancer,
                                              predict(m, type = "response"),
                                              quiet = TRUE)))
}

single_adj$P_adjusted <- p.adjust(single_adj$P_value, method = "bonferroni")
single_adj

#Export
write.csv(or_adj, "logistic_odds_ratios_adjusted.csv")
write.csv(single_adj, "logistic_single_gene_adjusted.csv", row.names = FALSE)
