```{r}
library(edgeR)
counts <- read.table( "https://raw.githubusercontent.com/jmvillalobos/RNAseq_curso2025/refs/heads/main/Cara_RNAc90_counts.txt",
                     header = TRUE, row.names = 1, sep = "\t")
dim(counts)
head(counts[,1:4])

#SE LIMPIAN LOS NOMBRES, ELIMINANDO LOS 14 ULTIMOS CARACTERES Y OTROS SUFIJOS Y CREA UN FACTOR CON LOS NOMBRES DE GRUPO DE CADA MUESTRA
grp_names <- sub("..............$", "", colnames(counts)) 
grp <- factor(grp_names, levels = c("H9","H10","H11","H12","H13","H14","H15","H16","T1","T2","T3","T4","T5","T6","T7","T8"))
table(grp)

#CREACIÓN DEL OBJETO DGELIST
dge <- DGEList(counts = counts, group = grp)

# Filtro de genes poco expresados
keep <- filterByExpr(dge, group = grp)
dge  <- dge[keep, , keep.lib.sizes = FALSE]
summary(keep); dim(dge)

#normalización de los datos
dge <- calcNormFactors(dge, method = "TMM")
dge$samples


#depurar los 0
cols <- as.integer(dge$samples$group)  # 1..4
plotMDS(dge, top = 500,
        labels = grp_names,
        col    = cols,
        main   = "MDS: separación por grupo (top=500 genes)"
)

```

#Selección de un grupo

```{r}
### ---- 1. Limpiar nombres de las columnas ----
grp_names <- sub("..............$", "", colnames(counts))
colnames(counts) <- grp_names  # asegurarse de usar los nombres limpios

grp_names <- sub("..............$", "", colnames(counts)) 
grp <- factor(grp_names, levels = c("H9","H10","H12","H14","H15","H16"))
table(grp)

### ---- 2. Seleccionar solo las muestras de interés ----
samples_keep <- c("H9","H10","H12","H14", "H15","H16")
counts_sub <- counts[, colnames(counts) %in% samples_keep]
counts_sub <- counts_sub[rowSums(counts_sub) != 0, ]

### ---- 3. Definir los grupos ----
grupo1 <- c("H9","H14","H16")
grupo2 <- c("H10","H12","H15")

grp_sub <- ifelse(colnames(counts_sub) %in% grupo1, "Grupo1", "Grupo2")
grp_sub <- factor(grp_sub, levels = c("Grupo1","Grupo2"))

### 4. Crear DGEList para el subset
dge_sub <- DGEList(counts = counts_sub, group = grp_sub)

# Filtro de genes poco expresados
keep <- filterByExpr(dge_sub, group = grp_sub)
dge_sub <- dge_sub[keep,, keep.lib.sizes = FALSE]
summary(keep); dim(dge_sub)

# Normalización
dge_n <- calcNormFactors(dge_sub, method = "TMM")
dge_n$samples
cols <- as.integer(dge_n$samples$group)  # 1..4
plotMDS(dge_n, top = 500,
        labels = colnames(dge_n),
        col    = cols,
        main   = "MDS: separación por grupo (top=500 genes)")
# Si desea usar TODOS los genes, descomente:
plotMDS(dge_n, top = nrow(dge_n), labels = colnames(dge_n), col = cols,
         main = "MDS: separación por grupo")

design <- model.matrix(~ 0 + dge_n$samples$group)
colnames(design_n) <- levels(dge_n$samples$group)
design_n
#Dispersión (versión clásica de tu script)
dge_n <- estimateGLMCommonDisp(dge_n, design = design)
dge_n <- estimateGLMTrendedDisp(dge_n, design = design)
dge_n <- estimateGLMTagwiseDisp(dge_n, design = design)

print(dge_n$common.dispersion)




```

```{r}
```

```{r}
### Ajustar el modelo lineal
fit <- glmFit(dge_n, design)

### Definir contraste: Grupo1 vs Grupo2
contVector <- c("Grupo1_vs_Grupo2" = "Grupo1 - Grupo2")
contMatrix <- makeContrasts(contrasts = contVector, levels = design_n)
colnames(contMatrix) <- names(contVector)
contMatrix

### Parámetros
alpha  <- 0.05   # FDR
minLFC <- 1   # |log2FC| mínimo
outpathcount <- "resultados"  # cambia a tu carpeta de salida
dir.create(outpathcount, showWarnings = FALSE)


library(pheatmap)
for (comp in colnames(contMatrix)) {
  cat("===>", comp, "\n")
  
  lrt   <- glmLRT(fit, contrast = contMatrix[, comp])
  topTab <- topTags(lrt, n = Inf)$table
  
  deGenes      <- rownames(topTab)[topTab$FDR < alpha & abs(topTab$logFC) >  minLFC]
  deGenes_up   <- rownames(topTab)[topTab$FDR < alpha & (topTab$logFC)   >  minLFC]
  deGenes_down <- rownames(topTab)[topTab$FDR < alpha & (topTab$logFC)   < -minLFC]
  
  print(length(deGenes)); print(length(deGenes_up)); print(length(deGenes_down))
  
   counts_sub <- counts[, colnames(counts) %in% samples_keep]   # tu selección de columnas
  counts_sub <- counts_sub[rowSums(counts_sub) != 0, ]       # descartar genes con todos ceros
  
  normalizados= cpm(counts_sub)
  normalizados_diferenciales= normalizados[deGenes,]



### Loop por comparaciones
for (comp in colnames(contMatrix)) {
  cat("===>", comp, "\n")
  
  lrt   <- glmLRT(fit, contrast = contMatrix[, comp])
  topTab <- topTags(lrt, n = Inf)$table
  
  # Genes diferencialmente expresados
  deGenes      <- rownames(topTab)[topTab$FDR < alpha & abs(topTab$logFC) >  minLFC]
  deGenes_up   <- rownames(topTab)[topTab$FDR < alpha & (topTab$logFC)   >  minLFC]
  deGenes_down <- rownames(topTab)[topTab$FDR < alpha & (topTab$logFC)   < -minLFC]
  
  cat("Total DEGs:", length(deGenes), 
      "Up:", length(deGenes_up), 
      "Down:", length(deGenes_down), "\n")
  normalizados_diferenciales= normalizados[deGenes,]
library(pheatmap)
head(normalizados_diferenciales)
pheatmap(normalizados_diferenciales)
  
 normalizados <- cpm(dge_n, log = TRUE)  # usa objeto normalizado
  if (length(deGenes) > 1) {
    normalizados_diferenciales <- normalizados[deGenes, , drop = FALSE]
    pheatmap(normalizados_diferenciales, scale = "row",
             main = paste("Heatmap -", comp))
  }
  # Smear plot a PDF
 # pdf(file.path(outpathcount, paste0("Smear_", comp, ".pdf")))
 # plotSmear(lrt, de.tags = deGenes, ylab = paste(comp, "logFC"))
  #abline(h = c(1, -1), col = "blue", lty = 2)
  #dev.off()
  
  # Exportar resultados
  #write.table(topTab,      file = file.path(outpathcount, paste0(comp, "_table.txt")),
   #           row.names = TRUE, col.names = NA, quote = FALSE, sep = "\t")
  #write.table(deGenes_up,  file = file.path(outpathcount, paste0(comp, "_up.txt")),
    #          row.names = TRUE, col.names = NA, quote = FALSE, sep = "\t")
  #write.table(deGenes_down,file = file.path(outpathcount, paste0(comp, "_down.txt")),
   #           row.names = TRUE, col.names = NA, quote = FALSE, sep = "\t")
  
  # Heatmap con los genes diferenciales
 
}
}
library(ggplot2)

# Suponiendo que topTab tiene columnas logFC y FDR
topTab$significant <- with(topTab, ifelse(FDR < 0.05 & abs(logFC) > 1, "Sí", "No"))

ggplot(topTab, aes(x = logFC, y = -log10(FDR), color = significant)) +
  geom_point() +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "Volcano plot",
       x = "log2 Fold Change",
       y = "-log10(FDR)") +
  theme_minimal()


```


```{r}
#tabla de expresión
# 1. Tabla de expresión normalizada (todos los genes)
expr_matrix <- cpm(dge_n, log = TRUE)
head(expr_matrix)

# 2. Expresión solo de genes diferenciales
expr_diff <- expr_matrix[deGenes, , drop = FALSE]
head(expr_diff)    

# 3. Resultados estadísticos de la prueba diferencial
results <- topTags(lrt, n=Inf)$table
head(results)
