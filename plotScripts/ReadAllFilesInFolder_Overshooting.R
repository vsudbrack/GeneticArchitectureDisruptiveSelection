library(dplyr)
library(ggplot2)
library(stringr)
library(patchwork)
library(DescTools)

# Goes through all mutInfo files in the same folder
#folder = "/work/FAC/FBM/DEE/cmullon/default/genarch/"
folder = "~/Downloads/"
names = list.files(path=folder, 
                   pattern="PlotsForLoadBiallelic_FINAL_0_loadInfo_*", 
                   full.names=TRUE, recursive=FALSE)

# Summary statistics is saved here
results = data.frame()

for (filename in names){
  row = read.table(filename, 
                   col.names = c("GEN", "N.ALL", "N.ONE", "N.FIVE", "N.TEN", "N.INV", "VAR.Z", "SKEW.Z", "LOAD.POP", "LOAD.IND", "VAR.LOAD", "AVG.MUT", "AVG.FREQ"),
                   row.names = NULL)
  
  filename = substr(filename, 1, nchar(filename) - 4)
  
  pts = str_split(filename, "_")
  row$GAMMA  = as.numeric(gsub("[A-Z, a-z, =]", '', pts[[1]][str_detect(pts[[1]], 'gamma=' )]))
  row$FST  = as.numeric(gsub("[A-Z, a-z, =]", '', pts[[1]][str_detect(pts[[1]], 'FST=' )]))
  row$EST  = as.numeric(gsub("[A-Z, a-z, =]", '', pts[[1]][str_detect(pts[[1]], 'EST=' )]))
  row$VARG = as.numeric(gsub("[A-Z, a-z, =]", '', pts[[1]][str_detect(pts[[1]], 'varg=')]))

  results = rbind(results, row)
}

## Write each results into a csv
write.csv(results, "~/Downloads/resultsPlotsForLoadBiallelic_FINAL_h=0.25_s=0.005_rare_backmutation.txt")


