#### Summary stats
  
library(readxl)
  
data <- read_excel("C:/Users/maria/Desktop/Statistics/GSE44076_colorectal_cancer/GSE44076/GSE44076_normalised.csv.xlsx",
                     skip = 3, col_names = FALSE)
colnames(data) <- c("Patient_ID", "TP53", "KRAS", "MYC", "MMP7", "EPCAM")

healthy <- data[1:50, -1]
normal  <- data[51:140, -1]
tumor   <- data[141:230, -1]
  
#Structure
dim(data)       #Number of samples and variables
str(data)       #Data types
head(data)
summary(data)
  
#descriptive statistics for each gene
genes <- data[, -1]  #Exclude patient ID
  
stats <- data.frame(
    Gene = names(genes),
    Mean = sapply(genes, mean, na.rm = TRUE),
    Median = sapply(genes, median, na.rm = TRUE),
    SD = sapply(genes, sd, na.rm = TRUE),
    Min = sapply(genes, min, na.rm = TRUE),
    Max = sapply(genes, max, na.rm = TRUE),
    Q1 = sapply(genes, quantile, probs = 0.25, na.rm = TRUE),
    Q3 = sapply(genes, quantile, probs = 0.75, na.rm = TRUE)
  )
print(round(stats[, -1], 3))
  

#Export
write.csv(stats, "summary.csv", row.names = FALSE)

#gene expression distributions
boxplot(genes, main = "Gene Expression, All samples", 
        ylab = "Normalised Gene Expression", col = "purple")

par(mfrow = c(1, 3))

#3 groups, with all genes
boxplot(healthy, main = "Healthy", ylab = "Normalised Gene Expression", col = "#1F3A5F")
boxplot(normal, main = "Normal", ylab = "Normalised Gene Expression", col = "#6EA8FE")
boxplot(tumor, main = "Tumor", ylab = "Normalised Gene Expression", col = "#58A8A8")

#Assigning group labels
data$Group <- factor(
  c(rep("Healthy", 50),
    rep("Normal", 90),
    rep("Tumor", 90)),
  levels = c("Healthy", "Normal", "Tumor")
)

par(mfrow = c(2, 3))

for (gene in c("TP53", "KRAS", "MYC", "MMP7", "EPCAM")) {
  
  boxplot(data[[gene]] ~ data$Group, main = gene,
          xlab = "Group", ylab = "Normalised Expression",
          col = c("#1F3A5F", "#6EA8FE", "#58A8A8"))
}

#Histograms
for (gene in c("TP53", "KRAS", "MYC", "MMP7", "EPCAM")) {
  
  breaks <- seq(min(data[[gene]]), max(data[[gene]]), length.out = 12)
  
  h1 <- hist(healthy[[gene]], breaks = breaks, plot = FALSE)
  h2 <- hist(normal[[gene]], breaks = breaks, plot = FALSE)
  h3 <- hist(tumor[[gene]], breaks = breaks, plot = FALSE)
  
  ymax <- max(h1$density, h2$density, h3$density)
  
  plot(h1, freq = FALSE, col = adjustcolor("#1F3A5F", 0.5), main = gene,
       xlab = "Normalised Expression", ylim = c(0, ymax * 1.1))
  plot(h2, freq = FALSE, add = TRUE, col = adjustcolor("#6EA8FE", 0.5))
  plot(h3, freq = FALSE, add = TRUE, col = adjustcolor("#58A8A8", 0.5))
  legend("topright", legend = c("Healthy", "Normal", "Tumor"),
         fill = c("#1F3A5F", "#6EA8FE", "#58A8A8"), cex = 0.7)
}

par(mfrow = c(1, 1))


##### Section 2 for age and sex distribution 
metadata <- read_excel(
  "C:/Users/maria/Desktop/Statistics/GSE44076_colorectal_cancer/GSE44076/metadata_GSE44076.xlsx")

dim(metadata)
head(metadata)
str(metadata)

#summary 
summary(metadata$refinebio_age)
sd(metadata$refinebio_age, na.rm = TRUE)

#sex distribution
sex_count <- table(metadata$refinebio_sex)
sex_percent <- prop.table(sex_count) * 100

sex_count
sex_percent

#Matching metadata to gene expression samples
metadata <- metadata[ match(data$Patient_ID, metadata$refinebio_accession_code), ]

#Assigning group labels
metadata$Group <- factor(
  c(rep("Healthy", 50),
    rep("Normal", 90),
    rep("Tumor", 90)),
  levels = c("Healthy", "Normal", "Tumor") )

table(metadata$Group)
sum(is.na(metadata$refinebio_accession_code))


### merge normal and tumor as one group and rename healthy as control 
#Age histogram 
hist(metadata$refinebio_age, main = "Age Distribution",
     xlab = "Age (years)", col = "purple", breaks = 10)

# Age distribution for each group
par(mfrow = c(1, 2))

for (group in levels(metadata$Group)) {
  
  hist(metadata$refinebio_age[metadata$Group == group],
       main = paste("Age -", group),
       xlab = "Age (years)",
       xlim = range(metadata$refinebio_age, na.rm = TRUE),
       breaks = seq(30, 100, by = 5),
       col = c(Healthy = "#1F3A5F",
               Normal = "#6EA8FE",
               Tumor = "#58A8A8")[group])
}

#Sex distribution barplot
#sex_count <- table(metadata$refinebio_sex, metadata$Group)
sexDist_percent <- prop.table(sex_count, margin = 2) * 100

barplot(sexDist_percent,
        beside = TRUE,
        main = "Sex Distribution by Group (%)",
        xlab = "Group",
        ylab = "Percentage (%)",
        col = c("pink", "lightblue"),
        legend.text = TRUE)


#Age by sex
par(mfrow = c(1, 3))

for (group in levels(metadata$Group)) {
  
  boxplot(refinebio_age ~ refinebio_sex,
          data = subset(metadata, Group == group),
          main = paste("Age by Sex -", group),
          xlab = "Sex",
          ylab = "Age (years)",
          ylim = range(metadata$refinebio_age, na.rm = TRUE),
          col = c("pink", "lightblue"))
}

par(mfrow = c(1, 1))


#### butterfly plot with healthy vs Tumor
#Mean expression for each gene
healthy_mean <- colMeans(healthy, na.rm = TRUE)
tumor_mean <- colMeans(tumor, na.rm = TRUE)

#Butterfly plot
barplot(-healthy_mean, horiz = TRUE, col = "#1F3A5F", 
        xlim = c(-max(healthy_mean), max(tumor_mean)), las = 1, axes = FALSE) 

barplot(tumor_mean, horiz = TRUE, col = "#58A8A8", add = TRUE, axes = FALSE)
axis(1, at = pretty(c(-healthy_mean, tumor_mean)),
     labels = abs(pretty(c(-healthy_mean, tumor_mean))))
abline(v = 0, col = "black")
legend("topright", legend = c("Healthy", "Tumor"), fill = c("#1F3A5F", "#58A8A8"))

#Mean expression for each group
group_means <- rbind(
  Healthy = colMeans(healthy, na.rm = TRUE),
  Normal = colMeans(normal, na.rm = TRUE),
  Tumor = colMeans(tumor, na.rm = TRUE) )

#Multiple lines plot
matplot(t(group_means),
        type = "b",pch = 16, lty = 1, lwd = 2,
        col = c("#1F3A5F", "#6EA8FE", "#58A8A8"), xaxt = "n",
        xlab = "Gene", ylab = "Mean Normalised Expression")
axis(1, at = 1:5, labels = colnames(group_means))
legend("topright", legend = c("Healthy", "Normal", "Tumor"),
       col = c("#1F3A5F", "#6EA8FE", "#58A8A8"), lty = 1,
       pch = 16, lwd = 2,cex = 0.8)
