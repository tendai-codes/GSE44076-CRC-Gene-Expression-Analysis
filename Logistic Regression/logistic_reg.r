rm(list = ls())

#### Logistic Regression: Tumor vs Control

library(readxl)
library(pROC)
library(car)                #Multicollinearity check
library(logistf)            #Firth logistic regression
library(detectseparation)   #Separation check


data <- read_excel("C:/Users/maria/Desktop/Statistics/GSE44076_colorectal_cancer/GSE44076/GSE44076_normalised.csv.xlsx",
                   skip = 3, col_names = FALSE)

colnames(data) <- c("Patient_ID", "TP53", "KRAS", "MYC", "MMP7", "EPCAM")

#Group labels
data$Group <- factor(
  c(rep("Control", 50),
    rep("Normal", 90),
    rep("Tumor", 90)),
  levels = c("Control", "Normal", "Tumor") )

genes <- c("TP53", "KRAS", "MYC", "MMP7", "EPCAM")


#### 1. Preparing the data
log_data <- subset(data, Group %in% c("Control", "Tumor"))
log_data <- as.data.frame(log_data)
log_data$Group <- droplevels(log_data$Group)

#Outcome: 0 = Control, 1 = Tumor
log_data$Cancer <- ifelse(log_data$Group == "Tumor", 1, 0)

table(log_data$Group, log_data$Cancer)

#Standardize the genes (mean 0, SD 1)
#Each OR represents the change in tumor odds for a 1 SD increase in gene expression
log_data[genes] <- scale(log_data[genes])

#### 1a. Checking for separation
separation <- glm( Cancer ~ TP53 + KRAS + MYC + MMP7 + EPCAM, data = log_data,
                   family = binomial, method = detect_separation )
separation

#Separation: TRUE indicates that standard logistic regression cannot reliably estimate all coefficients.

#### 2. Firth logistic regression with all 5 genes
model <- logistf( Cancer ~ TP53 + KRAS + MYC + MMP7 + EPCAM, data = log_data)
summary(model)

#Odds ratios with 95% confidence intervals
or_table <- data.frame(
  OR = exp(coef(model)),
  Lower = exp(model$ci.lower),
  Upper = exp(model$ci.upper),
  P_value = model$prob )

or_table <- or_table[-1, ]    #Remove intercept

print(signif(or_table, 4))

#OR > 1: higher expression is associated with higher tumor odds
#OR < 1: higher expression is associated with lower tumor odds
#OR = 1: no estimated association

#### 3. Multicollinearity check
round(cor(log_data[genes]), 2)

#Variance inflation factor (VIF)
vif_model <- lm( Cancer ~ TP53 + KRAS + MYC + MMP7 + EPCAM, data = log_data)
vif(vif_model)

#### 4. One gene at a time
single <- data.frame(Gene = genes, OR = NA, Lower = NA,
                     Upper = NA, P_value = NA, AUC = NA)

for (i in seq_along(genes)) {
  
  m <- logistf(
    as.formula(paste("Cancer ~", genes[i])),
    data = log_data
  )
  
  single$OR[i]      <- exp(coef(m)[2])
  single$Lower[i]   <- exp(m$ci.lower[2])
  single$Upper[i]   <- exp(m$ci.upper[2])
  single$P_value[i] <- m$prob[2]
  
  single$AUC[i] <- as.numeric(
    auc(roc(log_data$Cancer,
            predict(m, type = "response"),
            levels = c(0, 1),
            direction = "<",
            quiet = TRUE))
  )
}

#Bonferroni correction for testing 5 genes
single$P_adjusted <- p.adjust( single$P_value, method = "bonferroni")
single

#### 5. Model validation
val_data <- subset(data, Group %in% c("Control", "Tumor"))
val_data <- as.data.frame(val_data)
val_data$Cancer <- ifelse(val_data$Group == "Tumor", 1, 0)


#### 5a. Training and testing split
set.seed(123)

#Select 70% from each group for training
train_idx <- c(
  sample(which(val_data$Cancer == 0), 35),
  sample(which(val_data$Cancer == 1), 63) )

train <- val_data[train_idx, ]
test  <- val_data[-train_idx, ]

#Check the distribution of samples
table(train$Cancer)
table(test$Cancer)

#### 5b. Standardization
#mean and SD using training data only
train_mean <- sapply(train[genes], mean)
train_sd   <- sapply(train[genes], sd)

#Standardize 
train[genes] <- scale(train[genes], center = train_mean, scale = train_sd)
test[genes] <- scale(test[genes], center = train_mean, scale = train_sd)

#### 5c. Training the model
model_train <- logistf( Cancer ~ TP53 + KRAS + MYC + MMP7 + EPCAM, data = train )

#Predict tumor probabilities using the testing data
prob_test <- predict( model_train, newdata = test, type = "response" )

#### 5d. Model performance
#ROC curve and AUC
roc_test <- roc( test$Cancer, prob_test, levels = c(0, 1), direction = "<" )

auc(roc_test)

#95% confidence interval for testing AUC
ci.auc(roc_test)

#Converting predicted probabilities into predicted classes
#Probability > 0.5 = Tumor
#Probability <= 0.5 = Control
pred_test <- ifelse(prob_test > 0.5, 1, 0)

#Confusion matrix
conf <- table( Predicted = factor(pred_test, levels = c(0, 1)),
               Actual = factor(test$Cancer, levels = c(0, 1)) )

conf

#Accuracy: proportion of all correctly classified samples
accuracy <- sum(diag(conf)) / sum(conf)

#Sensitivity: proportion of correctly identified tumors
sensitivity <- conf["1", "1"] / sum(conf[, "1"])

#Specificity: proportion of correctly identified controls
specificity <- conf["0", "0"] / sum(conf[, "0"])

#Summary of model performance
performance <- data.frame(
  Accuracy = accuracy,
  Sensitivity = sensitivity,
  Specificity = specificity,
  AUC = as.numeric(auc(roc_test)) )
print(round(performance, 4))

#### 6. Visualization
par(bg = "#E2E2E2", mfrow = c(1, 1))

#### 6a. ROC curve (testing data)
plot(roc_test, main = "ROC Curve, Testing Data", col = "#58A8A8", 
     lwd = 3, print.auc = TRUE)

#### 6b. Odds ratio plot
plot(or_table$OR, 1:5,
     log = "x",
     xlim = range(c(or_table$Lower, or_table$Upper, 1)),
     pch = 16,
     col = "#58A8A8",
     cex = 1.5,
     yaxt = "n",
     ylab = "",
     xlab = "Odds Ratio (log scale)",
     main = "Odds Ratios (per 1 SD)")

segments(or_table$Lower, 1:5,
         or_table$Upper, 1:5,
         col = "#58A8A8",lwd = 2)

axis(2, at = 1:5, labels = rownames(or_table), las = 1)
abline(v = 1, lty = 2)

#### 6c. Single-gene AUC plot
barplot(single$AUC, names.arg = single$Gene, col = "#6EA8FE",
        ylim = c(0, 1), ylab = "AUC",
        main = "Single-gene AUC (Full Dataset)")
abline(h = 0.5, lty = 2)

#### 7. Export results
write.csv(or_table, "firth_odds_ratios.csv")
write.csv(single, "firth_single_gene.csv", row.names = FALSE)
write.csv(performance, "firth_model_performance.csv", row.names = FALSE)
write.csv(as.data.frame.matrix(conf), "firth_confusion_matrix.csv")
