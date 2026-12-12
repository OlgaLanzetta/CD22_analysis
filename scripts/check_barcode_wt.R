library(rhdf5)
h5ls("/home/olgalanzetta/Documenti/KW13902_JHu/Cellranger_olga/CD22follicular_tdRFP_wt/outs/per_sample_outs/CD22follicular_Sample5/count/sample_filtered_feature_bc_matrix.h5")  # guarda la struttura
barcodes_orig <- h5read("/home/olgalanzetta/Documenti/KW13902_JHu/Cellranger_olga/CD22follicular_tdRFP_final//outs/per_sample_outs/CD22follicular_Sample5/count/sample_filtered_feature_bc_matrix.h5", "matrix/barcodes")
barcodes_wt <- h5read("/home/olgalanzetta/Documenti/KW13902_JHu/Cellranger_olga/CD22follicular_tdRFP_wt/outs/per_sample_outs/CD22follicular_Sample5/count/sample_filtered_feature_bc_matrix.h5", "matrix/barcodes")

length(barcodes_orig)
length(barcodes_wt)
length(intersect(barcodes_orig, barcodes_wt))
length(setdiff(barcodes_orig, barcodes_wt))  # barcode in originale ma non in wt
length(setdiff(barcodes_wt, barcodes_orig))  # barcode in wt ma 
