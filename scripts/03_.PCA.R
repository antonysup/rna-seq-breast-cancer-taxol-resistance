# Load required packages
library(tidyverse)
library(DT)
library(gt)
library(plotly)

# Define sample groups
group <- factor(group)
group <- studydesign$group

# Principal Component Analysis (PCA)
pca.res <- prcomp(t(log2.cpm.filtered.norm), scale.=F, retx=T)
pc.var <- pca.res$sdev^2 # sdev^2 captures these eigenvalues from the PCA result
# Calculate the percentage of variation explained by each principal component
pc.per <- round(pc.var/sum(pc.var)*100, 1) 
pca.res.df <- as_tibble(pca.res$x)

# Create a PCA scatter plot to visualise sample clustering
pca.plot <- ggplot(pca.res.df) +
  aes(x=PC1, y=PC2, label=sampleLabels, color = group) +
  geom_point(size=4) +
  stat_ellipse() +
  xlab(paste0("PC1 (",pc.per[1],"%",")")) + 
  ylab(paste0("PC2 (",pc.per[2],"%",")")) +
  labs(title="PCA plot",
       caption=paste0("produced on ", Sys.time())) +
  coord_fixed() +
  theme_bw()

ggplotly(pca.plot)

# Calculate average expression for resistant and sensitive samples
mydata.df <- mutate(
  log2.cpm.filtered.norm.df,
  
  resistant.AVG = (RS19 + RS20 + RS21) / 3,
  
  sensitive.AVG = (SS25 + SS26 + SS27) / 3,
  
# Calculate log2 fold change: resistant compared with sensitive
  LogFC = resistant.AVG - sensitive.AVG) %>%
  mutate_if(is.numeric, round, 2)

# Create an interactive table showing gene IDs, group averages and LogFC
datatable(
  mydata.df[, c(1, 8:10)],
  extensions = c("KeyTable", "FixedHeader"),
  filter = "top",
  options = list(
    keys = TRUE,
    searchHighlight = TRUE,
    pageLength = 10,
    lengthMenu = c(10, 25, 50, 100)
  )
)
