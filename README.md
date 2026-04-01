# 🧬 Pipeline Integrado para Cruzar Genes (OMIM + DisGeNET + MARRVEL) com DEGs do GEO  
### Documento completo em Markdown

---

## 1. Introdução

Este pipeline descreve como:

- baixar e processar dados de expressão gênica do GEO  
- identificar genes diferencialmente expressos (DEGs)  
- cruzar DEGs com a lista integrada de genes associados a ALD/ASH  
- gerar arquivos prontos para análise de redes no Cytoscape  
- construir redes funcionais usando STRING e GeneMANIA  
- realizar clusterização e enriquecimento funcional  

---

## 2. Pipeline para Cruzar Lista de Genes com DEGs do GEO

A seguir está um pipeline completo em **R**, usando **GEOquery**, **limma**, **DESeq2** e integração com sua lista de genes.

---

### 2.1 Baixar dados do GEO

```r
library(GEOquery)

gse <- getGEO("GSEXXXXX", GSEMatrix = TRUE)
expr <- exprs(gse[[1]])
pdata <- pData(gse[[1]])
```


### 2.2 Preparar metadados e modelo experimental
group <- factor(pdata$condition)  # Ex: "Control" vs "ALD"
design <- model.matrix(~ group)

### 2.3 Normalização e identificação de DEGs (limma)

```
library(limma)

fit <- lmFit(expr, design)
fit <- eBayes(fit)
deg <- topTable(fit, coef = 2, number = Inf)
```


### 2.4 Filtrar DEGs significativos
Critérios recomendados:
- log2FC > 1
- FDR < 0.05

```
deg_sig <- deg[abs(deg$logFC) > 1 & deg$adj.P.Val < 0.05, ]
```


### 2.5 Importar sua lista integrada de genes ALD/ASH

```
gene_list <- read.csv("ALD_gene_list.csv")
```


### 2.6 Cruzar DEGs com sua lista de genes

```
intersect_genes <- intersect(rownames(deg_sig), gene_list$Gene)
```


### 2.7 Criar tabela final para Cytoscape

```
final <- merge(
  gene_list,
  deg_sig,
  by.x = "Gene",
  by.y = "row.names",
  all.x = TRUE
)

write.csv(final, "ALD_nodes_with_DEGs.csv", row.names = FALSE)
```


## 3. Tutorial Completo — Redes STRING + Cytoscape
Este tutorial descreve como construir redes funcionais usando sua lista de genes integrada.

### 3.1 Importar lista de genes no Cytoscape
- Abra o Cytoscape
- Vá em File → Import → Table → File
- Selecione seu arquivo CSV
- Defina Key Column = Gene
- Clique em Import

### 3.2 Gerar rede de interações usando STRING
- Vá em Apps → STRING
- Clique em Retrieve interactions
- Configure:
- Organismo: Homo sapiens
- Confidence score: 0.7 (high confidence)
- Clique em Import
STRING adicionará:
- interações proteína–proteína (PPIs)
- pesos de confiança
- anotações funcionais

### 3.3 Expandir a rede com GeneMANIA
- Vá em Apps → GeneMANIA
- Selecione sua lista de genes
- Configure:
- Networks: coexpression, pathways, colocalization
- Max added genes: 20–50
- Clique em Start
GeneMANIA adiciona:
- genes funcionalmente relacionados
- pesos de interação
- módulos funcionais

### 3.4 Identificar módulos (clusterização) com MCODE
- Vá em Apps → MCODE
- Clique em Analyze Network
- Parâmetros recomendados:
- Degree cutoff = 2
- Node score cutoff = 0.2
- K-core = 2
MCODE identifica módulos funcionais, como:
- inflamação
- fibrose
- lipogênese
- estresse oxidativo

### 3.5 Enriquecimento funcional com ClueGO
- Vá em Apps → ClueGO
- Selecione:
- GO Biological Process
- KEGG
- Reactome
- Parâmetros:
- p < 0.05 (Benjamini–Hochberg)
- Kappa score = 0.4
ClueGO gera:
- mapas funcionais
- agrupamento de vias
- gráficos de bolhas

### 3.6 Exportar rede final
- Vá em File → Export → Network
- Formatos recomendados:
- .cys (projeto completo)
- .png (figuras)
- .xgmml (interoperabilidade)

## 4. Metodologia da Busca dos Genes (OMIM + DisGeNET + MARRVEL)
Use este texto em Methods:

Identificação de genes associados a ALD/ASH
Genes associados a Alcohol-Associated Liver Disease (ALD), Alcoholic Steatohepatitis (ASH), Alcoholic Steatosis (AS) e Acute Alcoholic Hepatitis (AH) foram identificados por meio da integração de três bases biomédicas:
- DisGeNET
- Consultas com os termos:
“alcoholic liver disease”, “alcoholic steatohepatitis”, “alcoholic fatty liver”, “acute alcoholic hepatitis”.
- Extraídas associações gene–doença (GDA) com evidência humana.
- OMIM
- Buscas com os mesmos termos.
- Incluídos genes com associação causal, susceptibilidade ou relevância fisiopatológica.
- MARRVEL/Harmonizome
- Extraídos genes com coexpressão, participação em vias, interações funcionais e dados de knockout.
As listas foram unificadas, categorizadas funcionalmente e usadas como entrada para análises de rede no Cytoscape.

### 5. Conclusão
Este documento fornece:
- pipeline completo para cruzar DEGs com genes associados a ALD
- tutorial detalhado para construção de redes funcionais
- metodologia replicável para manuscritos e relatórios

---





