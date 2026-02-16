#######################################################################################
### Random forest analysis of environmental variables as predictors of SNP identity ###
#######################################################################################

####Load packages####
library(randomForest)
library(caret)
library(reshape2)
library(plyr)

####Data files####

#X=Environmental Variables
#Input is AraClim variables for Arabidopsis accessions

#Y=Genotypes
#Input is SNP identities for Arabidopsis accessions for single SNPs
#See example data for both

####Run the model####

Files = list.files(pattern = "*_rF.csv")
for (f in Files){
  X_=read.csv("AraClim.csv",header=T) #read AraClim
  rownames(X_)=paste("X",X_$id,sep="") #rownames as ID column ie. X98733
  X_=X_[,c(2,8:(which(names(X_)=="Bailey_ecoregions")-1))]#only include variables up to Bailey ecoregions
  X_[,1:ncol(X_)]=Filter(is.numeric, X_[,1:ncol(X_)])#only include numeric variables, no qualitative
  X_=na.omit(X_)#omit NA rows
  X_=X_[,-3] #delete ID col
  X_=t(X_)  #transpose
  
  Y=read.csv(f) #read SNPs
  rownames(Y)=paste("Chr",Y[,1],sep="") #name the SNP by Chr and bp position
  Y=Y[,colnames(Y) %in% colnames(X_)] #only include accessions represented in AraClim
  Y[Y[,] == "TRUE"] <- 2 #correct weird replacement of T's with TRUE
  Y[Y[,] == "T"] <- 2 #correct weird replacement of T's with TRUE
  Y[Y[,] == "A"] <- 1 
  X_=t(X_)#re-transpose X
  Y=data.frame(t(Y[,]))#transpose Y
  X=X_[rownames(X_) %in% rownames(Y),] #get data frames the same length

  X_data = (X[,1:ncol(X)])
  Y_data = as.factor(Y[,1])
  
  #run the Random Forest
  control <- trainControl(method="repeatedcv", number=10, repeats=10)
  mtry <- sqrt(ncol(X))

  RFmodel <- train(x=X_data,y=Y_data,
                   method="rf",
                   metric="Accuracy", 
                   tuneGrid=expand.grid(.mtry=mtry),
                   trControl=control,
                   na.action = na.omit,
                   importance = TRUE
  )
  
  IMP=varImp(RFmodel)
  assign(paste("IMP_",substr(f,6,13),sep=""),IMP$importance)

}


####Average the variable importance across the SNPs####

IMP_mean_=cbind(IMP_11060633$"1",IMP_11061055$"1",IMP_11062175$"1")
IMP_mean_=data.frame(IMP_mean_)
IMP_mean=as.vector(rowMeans(IMP_mean_))
names(IMP_mean)=rownames(IMP_11060633)

####Plot mean variable importance####

#Assign colour groupings to the variables
COL=read.csv("AraClim_var.csv",header=T)
IMP_col=mapvalues(names(IMP_mean), from=as.character(COL[,1]), to=as.character(COL[,3]))
IMP_col[IMP_col == "lat"] <- "#bebada"

Leg_col=c(Light="#fdb462",
          Temperature="#fb8072",
          Precipitation="#80b1d3",
          Geography="#bebada",
          Soil="#ffffb3",
          Ecology="#8dd3c7")

#Plot
svg("ELF3_3SNPs_Mean_IMP.svg",height=10,width=8)
par(mar=c(6,1,2,1))
barplot(IMP_mean[order(IMP_mean,decreasing=T)],col=IMP_col[order(IMP_mean,decreasing=T)],horiz=T,las=2,yaxt='n',border = NA,xlab=expression('Mean variable importance (R'^2*')'))
u=par("usr")
rect(0, 0, u[2], 10, border=grey(0.5),lwd=1.8)
segments(0,10,(u[1]+u[2])*1/2,(u[3]+u[4])*2/5,lty=2,col=grey(0.6),lwd=1.5)
segments(u[2],10,u[2],140,lty=2,col=grey(0.6),lwd=1.5)
legend("topright",legend=names(Leg_col),fill=Leg_col,border=NA,ncol=3,bty='n')
v=c(grconvertX(u[1:2], "user", "ndc"),grconvertY(u[3:4], "user", "ndc"))
v=c( (v[1]+v[2])*1/2, v[2], (v[3]+v[4])*2/5, (v[3]+v[4])*4/5 )
par(fig=v, new=TRUE, mar=c(5,12,0.5,0.5) ,mgp=c(.5,.5,0),las=2)
barplot(IMP_mean[order(IMP_mean,decreasing=T)][1:8],col=IMP_col[order(IMP_mean,decreasing=T)][1:8],horiz=T,las=2,border = NA,xlab='')
box(which="figure",col=grey(0.5),lwd=1.8)
dev.off()