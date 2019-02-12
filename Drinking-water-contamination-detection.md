This is the data analysis conducted for the manuscript:  
*******************
Besmer M.D., Sigrist J. A., Props R., Buysschaert B., Mao G., Boon N., Hammes F. (2017), ***Laboratory-scale simulation and real-time tracking of a microbial contamination event and subsequent shock-chlorination in drinking water***, Frontiers in Microbiology, doi: 10.3389/fmicb.2017.01900
*******************
Data can be downloaded from Flowrepository under [ID FR-FCM-ZY2V](https://flowrepository.org/experiments/1119) and the full repository is available [here](https://github.com/rprops/RealTime_Cont)
*******************
### Goal: Detect microbial contamination in a laboratory reactor using flow cytometric fingerprinting
```R
# Load libraries
library('Phenoflow')
library('ggplot2')
library('dplyr')

# path to data from flowrepository
# This data has already been denoised + normalized
# URL to data: https://flowrepository.org/id/FR-FCM-ZY2V
path <- "FlowRepository_FR-FCM-ZY2V_files/"

# Import .fcs data
flowData <- read.flowSet(path = path, transformation = FALSE, pattern = ".fcs")
flowData <- flowData[fsApply(x = flowData, FUN = function(x) nrow(x), use.exprs = TRUE)!= 0]

# Create gates for counting cells
sqrcut1 <- matrix(c(8.5,8.5,15,15,3,7.5,14,3)/16.53942,ncol=2, nrow=4)
colnames(sqrcut1) <- c("FL1-H","FL3-H")
polyGate1 <- polygonGate(.gate=sqrcut1, filterId = "Total Cells")
param <- c("FL1-H", "FL3-H", "SSC-H", "FSC-H")

# Order the samples according to the timepoint
# this will make plotting easier
names.order <- c()
for(i in 1: nrow(flowData@phenoData)){
    names.order[i] <- as.numeric(strsplit(rownames(flowData@phenoData[i]),"_")[[1]][1])
}
flowData <- flowData[order(names.order)]

# Extract volume for calculating cell densities
vol.temp <- c()
for(i in 1:length(flowData)){
    vol.temp[i] <- as.numeric(flowData[[i]]@description$`$VOL`)/1000
    }

# Extract the cell counts
s <- flowCore::filter(flowData, polyGate1)
TotalCount <- summary(s); TotalCount <- toTable(TotalCount)

# Store counts in dataframe
count_results <- data.frame(Counts = TotalCount$true, volume = vol.temp)
rownames(count_results) <- flowCore::sampleNames(flowData)

# Extract staining label from sample names
lab.chlor<-c()
for(i in 1:nrow(count_results)) lab.chlor[i] <- strsplit(strsplit(rownames(count_results)[i],"_")[[1]][5],".fcs")[[1]][1]
count_results$stain <- as.factor(lab.chlor)
```

```R
# Calculate fingerprint for beta-diversity analysis
fbasis <- flowBasis(flowData[count_results$stain == "SG"], param, nbin = 128, bw = 0.01, normalize = function(x) x)

# Perform PCoA
pcoa <- beta_div_fcm(fbasis, ord.type="pcoa")

### Add labels for chlorination
chlor.time <- c(); chlor.time[1:81] <- "Tap water"
chlor.time[17:31] <- "Contamination"
chlor.time[32:47] <- "Disinfection"
chlor.time[48:81] <- "Tap water (wash-in)"
chlor.time <- factor(chlor.time,levels = c("Tap water", "Contamination", "Disinfection","Tap water (wash-in)"))

### Plot beta-diversity analysis
p_beta <- plot_beta_fcm(pcoa, color = chlor.time, labels = c("Reactor phase"))+ ggtitle("") + 
  geom_point(shape = 21, size = 4, aes(fill = chlor.time))+
  labs(fill="Reactor phase",x=paste("PCoA axis 1 (",round(100*pcoa$eig/sum(pcoa$eig),1)[1],"%)", sep=""),y=paste("PCoA axis 2 (",round(100*pcoa$eig/sum(pcoa$eig),1)[2],"%)", sep=""))+
  scale_fill_manual(values = c("#0000b3", "#A020F0FF", "#FFA500FF","#66ccff"))+ 
  scale_color_manual(values = rep("black", 4))+
  theme_bw()+
  xlim(-0.3,0.4)
# Print plot
print(p_beta)
```
![fig_pcoa_arrows](https://cloud.githubusercontent.com/assets/19682548/23313698/c0d9dba6-fa8c-11e6-8c37-f15ca55003b2.png)

```R
count_results_SG <- count_results %>% filter(stain == "SG")
count_results_SG$time <- chlor.time
p_counts <- ggplot(data=count_results_SG, aes(x=seq(1:81),
                                              y=Counts/volume,color=time,fill=time)) + 
  scale_fill_manual(values = c("#0000b3", "#A020F0FF", "#FFA500FF","#66ccff"))+
  geom_point(size=4, shape=21, color="black")+labs(x="Time (min)", y="Cell density (cells/µL)",fill="Reactor phase")+ theme_bw()

# Print plot
print(p_counts)
```
![counts_disinfection_sg](https://cloud.githubusercontent.com/assets/19682548/23313940/b917c170-fa8d-11e6-8163-ee10c826970d.png)
