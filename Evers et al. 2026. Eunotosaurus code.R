### Load packaged

	require( geomorph )
	require( stringdist )
	require( ape )
	require( nlme )

###Clear workspace

	rm( list = ls() )

###Set working directory where landmark data is stored
###Unpack landmark data first from zipped folder

setwd( "Set working directory to landmark folder" )

## Load landmark data

temp.file <- list.files(pattern = ".csv")
landmark.data <- lapply (temp.file, read.csv, row.names=1)
names(landmark.data) <- gsub(".csv","",temp.file)

landmark.data.temp <- array(as.numeric(unlist(landmark.data)), dim = c(33, 3, 257)) #number of landmarks, number of dimensions (3D coordinates), number of specimens
dimnames(landmark.data.temp)[[3]] <- gsub(".csv","",temp.file)
dimnames(landmark.data.temp)[[1]] <- rownames(landmark.data[[1]])
dimnames(landmark.data.temp)[[2]] <- c("x","y","z")

## Load slider info

setwd( "Set working directory to folder with silder and specimen.info files" )
sliders <- read.csv("sliders.csv", row.names=1)
  sliders <- as.matrix(sliders)

#Load specimen info
  
specimen.info <- read.csv( "specimen.info.csv", header = TRUE  )
  specimen.info <- specimen.info[,1:12]
rownames( specimen.info ) <- dimnames(landmark.data.temp)[[3]]  
  
#Do GPA

GPA.data <- landmark.data.temp

GPA.labyrinth.all <- gpagen( GPA.data , curves = sliders , ProcD = F )
	labyrinth.Csize.all <- GPA.labyrinth.all$Csize
			labyrinth.Csize.all[ labyrinth.Csize.all > 3000 ] <- labyrinth.Csize.all[ labyrinth.Csize.all > 3000 ] / 1000
					names(labyrinth.Csize.all) <- specimen.info[names(labyrinth.Csize.all),'Species']
							which(labyrinth.Csize.all == max(labyrinth.Csize.all))	


##Taxonomic categories for plotting	

	plot.group <- as.character( specimen.info[, "Clade" ] )
		names(plot.group) <- specimen.info$Species
			unique(plot.group)

			
	good.colours <- function( n ) {
		c(   "#88CCEE" ,  "#D55E00" ,  "#CC79A7", "#0072B2" , "#117733", "#E69F00", "#999999" , "#AA4499", "#661100", "#DDCC77", "999933" )[ 1:n ]
		}
	
	# yellow #F0E442
	
		#For colour assignment
			specimen.order <- c( "Synapsida" , "Aves" , "Pseudosuchia" , "Lepidosauria" , "Archosauriformes", "Testudinata" , "Eunotosaurus" , "Pterosauria", "non-avian_dinosauromorphs", "indet-reptiles", "Sauropterygia")
	
			#Assign colours according to clades
				group.bg <- good.colours( length( unique( plot.group ) ) )[ match( plot.group , specimen.order ) ]
					names( group.bg ) <- plot.group
			
			#Assign symbols
			symbols <- ifelse( specimen.info[, "Status" ] == "fossil" , 23 , 21)
			
			
##Makes numbers for indentification of taxa in plot							

	taxon.numbers <- seq( 1:length(rownames(specimen.info)) )
	
	
		#DO PCA		
			PCA.labyrinth <- gm.prcomp( GPA.labyrinth.all$coords )
		#		superposed.lms <- GPA.labyrinth.all
		#			use.landmarks <- complied.landmarks.labyrinth[[ choose.pts ]]
	
		#Plot PCA			
			plot(PCA.labyrinth$x[,1], -PCA.labyrinth$x[,2],  pch = symbols , bg = group.bg, cex=2.5, ylim=c(-0.35,0.25), xlim=c(-0.5, 0.3) )
				#text(PCA.labyrinth$x[,1], PCA.labyrinth$x[,2], rownames(PCA.labyrinth$x), cex =0.05)
				text(PCA.labyrinth$x[,1], -PCA.labyrinth$x[,2], taxon.numbers, cex =0.5)
				legend( "bottomleft" , ncol=2, legend = specimen.order , pch = 21 , pt.bg = good.colours( length( unique( plot.group ) ) ) , cex = 1 , pt.cex = 2.5 , bty = "n" )
				legend( "topleft" , legend = c("extant", "fossil") , pch = c(21, 23) , pt.bg = c("white", "white") , cex = 1 , pt.cex = 2.5 , bty = "n" )
		
		#Write file for legend
		write.table( paste(specimen.info$Species, specimen.info$Specimen_number, sep="_") , file = "Taxon-numbers.txt") 
	
#3d plot of PC shape deformations
open3d()
par3d(windowRect = c(0,0,500,500))
mfrow3d(nr = 2, nc = 2, byrow = TRUE, sharedMouse = TRUE)


#In the lines where columns "1:10" are selected or de-selected you should change for the numbers that correspond to the fixed point landmarks of the inner ears

fixed.LMs <- c(1,11,12,23,24,33)

#PC1
plot3d(GPA.labyrinth.all$consensus[fixed.LMs,],box=F,axes=F,zlab='',xlab='',ylab='', size=.8,aspect='iso',type='s',col='grey80',lit=F)
plot3d(GPA.labyrinth.all$consensus[-fixed.LMs,], size=.5, col='grey85',add=T,aspect = F,type='s',lit=F)
lines.plot.temp <- rbind( sliders[ , 1:2 ] , sliders[ , 2:3 ] )
for( j in 1:nrow( lines.plot.temp ) ) { lines3d( GPA.labyrinth.all $consensus[ lines.plot.temp[j,] , ] , lwd =1 , col = 'grey85',add=T ) }
title3d('PC1 min')
plot3d(PCA.labyrinth$shapes$shapes.comp1$min[fixed.LMs,], size=1, col='red',add=T,type='s',lit=F)
plot3d(PCA.labyrinth$shapes$shapes.comp1$min[-fixed.LMs,], size=.6, col='darkblue',add=T,type='s',lit=F)

lines.plot.temp <- rbind( sliders[ , 1:2 ] , sliders[ , 2:3 ] )
for( j in 1:nrow( lines.plot.temp ) ) { lines3d( PCA.labyrinth$shapes$shapes.comp1$min[ lines.plot.temp[j,] , ] , lwd =1 , col = 'darkblue' ) }

plot3d(GPA.labyrinth.all$consensus[fixed.LMs,],box=F,axes=F,zlab='',xlab='',ylab='', size=.8,aspect='iso',type='s',col='grey80',lit=F)
plot3d(GPA.labyrinth.all$consensus[-fixed.LMs,], size=.5, col='grey85',add=T,aspect = F,type='s',lit=F)
lines.plot.temp <- rbind( sliders[ , 1:2 ] , sliders[ , 2:3 ] )
for( j in 1:nrow( lines.plot.temp ) ) { lines3d( GPA.labyrinth.all$consensus[ lines.plot.temp[j,] , ] , lwd =1 , col = 'grey85',add=T ) }
title3d('PC1 max')
plot3d(PCA.labyrinth$shapes$shapes.comp1$max[fixed.LMs,], size=1, col='red',add=T,type='s',lit=F)
plot3d(PCA.labyrinth$shapes$shapes.comp1$max[-fixed.LMs,], size=.6, col='darkblue',add=T,type='s',lit=F)

lines.plot.temp <- rbind( sliders[ , 1:2 ] , sliders[ , 2:3 ] )
for( j in 1:nrow( lines.plot.temp ) ) { lines3d( PCA.labyrinth$shapes$shapes.comp1$max[ lines.plot.temp[j,] , ] , lwd =1 , col = 'darkblue' ) }

#PC2 - changed because we inverted axes so that minumum is maximum


plot3d(GPA.labyrinth.all$consensus[fixed.LMs,],box=F,axes=F,zlab='',xlab='',ylab='',size=.8,aspect='iso',type='s',col='grey80',lit=F)
plot3d(GPA.labyrinth.all$consensus[-fixed.LMs,], size=.5, col='grey85',add=T,aspect = F,type='s',lit=F)
lines.plot.temp <- rbind( sliders[ , 1:2 ] , sliders[ , 2:3 ] )
for( j in 1:nrow( lines.plot.temp ) ) { lines3d( GPA.labyrinth.all$consensus[ lines.plot.temp[j,] , ] , lwd =1 , col = 'grey85',add=T ) }
title3d('PC2 min') #max but inverted
plot3d(PCA.labyrinth$shapes$shapes.comp2$max[fixed.LMs,], size=1, col='red',add=T,type='s',lit=F)
plot3d(PCA.labyrinth$shapes$shapes.comp2$max[-fixed.LMs,], size=.6, col='darkblue',add=T,type='s',lit=F)

lines.plot.temp <- rbind( sliders[ , 1:2 ] , sliders[ , 2:3 ] )
for( j in 1:nrow( lines.plot.temp ) ) { lines3d( PCA.labyrinth$shapes$shapes.comp2$max[ lines.plot.temp[j,] , ] , lwd =1 , col = 'darkblue' ) }


plot3d(GPA.labyrinth.all$consensus[fixed.LMs,],box=F,axes=F,zlab='',xlab='',ylab='', size=.8,aspect='iso',type='s',col='grey80',lit=F)
plot3d(GPA.labyrinth.all$consensus[-fixed.LMs,], size=.5, col='grey85',add=T,aspect = F,type='s',lit=F)
lines.plot.temp <- rbind( sliders[ , 1:2 ] , sliders[ , 2:3 ] )
for( j in 1:nrow( lines.plot.temp ) ) { lines3d( GPA.labyrinth.all$consensus[ lines.plot.temp[j,] , ] , lwd =1 , col = 'grey85',add=T ) }
title3d('PC2 max') #min but inverted (i.e., just name is changed)
plot3d(PCA.labyrinth$shapes$shapes.comp2$min[fixed.LMs,], size=1, col='red',add=T,type='s',lit=F)
plot3d(PCA.labyrinth$shapes$shapes.comp2$min[-fixed.LMs,], size=.6, col='darkblue',add=T,type='s',lit=F)

lines.plot.temp <- rbind( sliders[ , 1:2 ] , sliders[ , 2:3 ] )
for( j in 1:nrow( lines.plot.temp ) ) { lines3d( PCA.labyrinth$shapes$shapes.comp2$min[ lines.plot.temp[j,] , ] , lwd =1 , col = 'darkblue' ) }
