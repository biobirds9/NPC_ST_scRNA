library(Seurat)
library(tidyverse)

myeloid <- readRDS("myeloid_subcelltype_anno.rds")

my36colors <- c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
                '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8C549C', '#585658',
                '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
                '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
                '#712820', '#DCC1DD', '#CCE0F5', '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
                '#968175')

DC = subset(myeloid, myeloid_subcelltype == "cDC1" | myeloid_subcelltype == "cDC2" |
              myeloid_subcelltype == "mregDC" | myeloid_subcelltype == "Langerhans")

# Seurat stack function
DC_features = c("CLEC10A","CD1C","CD1E","FCER1A","IDO1","FLT3","CLEC9A","IRF4","LILRA4",
                "LAMP3","CCR7","FSCN1","CD274","CD207","CD1A","CD1E")

# Seurat stack function
# flip = TRUE flips the axes
VlnPlot(DC, features = DC_features, stack = TRUE,
        flip = TRUE, group.by = "myeloid_subcelltype", cols = my36colors) +
  theme(legend.position = "none") + ggtitle("DC marker genes")


myeloid = subset(myeloid, myeloid_subcelltype != "cDC1" & myeloid_subcelltype != "cDC2" &
                   myeloid_subcelltype != "mregDC" & myeloid_subcelltype != "Langerhans")

# Seurat stack function
mono_macro_features = c("FCGR3A","FCN1","VCAN","LILRB4","ISG15","CD163","IL10",
                        "APOBEC3A","THBS1","MKI67","STMN1","TOP2A",
                        "APOE","C1QA","C1QB","C1QC","OLR1","MMP9","APOC1",
                        "IFI27","SPP1","FOLR2","S100A12", "SELENOP","SERPINB2",
                        "ITGAM","TREM1","TREM2","IRF7","CXCL1","CXCL2","CXCL5",
                        "CXCL8","CCL20","INHBA", "NFKB1")

myeloid$myeloid_subcelltype = factor(myeloid$myeloid_subcelltype,
                                     levels = c("FCGR3A+Mono","FCGR3A-Mono",
                                                "proliferation+Mono","TREM2+Macro",
                                                "APOC1+Macro","SPP1+Macro",
                                                "FOLR2+Macro","CXCL5+Macro",
                                                "NFKB1+Macro"
                                     ))

# Seurat stack function
# flip = TRUE flips the axes
VlnPlot(myeloid, features = mono_macro_features, stack = TRUE,
        flip = TRUE, group.by = "myeloid_subcelltype", cols = my36colors) +
  theme(legend.position = "none") + ggtitle("mono_macro marker genes")