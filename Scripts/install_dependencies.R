cran<-c('dplyr','tidyr','tibble','readr','stringr','ggplot2','patchwork','vegan',
 'lmerTest','emmeans','car','ggh4x','sandwich','igraph','ggrepel','RColorBrewer',
 'reshape2','UpSetR','scales','rmarkdown','knitr','BiocManager')
missing<-setdiff(cran,rownames(installed.packages()))
if(length(missing))install.packages(missing,repos='https://cloud.r-project.org')
bioc<-setdiff(c('DESeq2','SummarizedExperiment'),rownames(installed.packages()))
if(length(bioc))BiocManager::install(bioc,ask=FALSE,update=FALSE)
