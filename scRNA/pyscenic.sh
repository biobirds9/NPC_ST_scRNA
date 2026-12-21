module load singularity/3.6.3

tfs=hs_hgnc_tfs.txt
feather=hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
tbl=motifs-v9-nr.hgnc-m0.001-o0.0.tbl
 
input_loom=Bm_counts.loom


singularity run aertslab-pyscenic-0.12.0.sif \
    pyscenic grn \
	--num_workers 20 \
	--output ./results/adj.counts.tsv \
	--method grnboost2 \
	$input_loom \
	$tfs


singularity run aertslab-pyscenic-0.12.0.sif \
	pyscenic ctx \
		./results/adj.counts.tsv $feather \
		--annotations_fname $tbl \
		--expression_mtx_fname $input_loom  \
		--mode "dask_multiprocessing" \
		--output ./results/reg.csv \
		--num_workers 20  \
		--mask_dropouts


singularity run aertslab-pyscenic-0.12.0.sif \
	pyscenic aucell \
		$input_loom \
		./results/reg.csv \
		--output ./results/Bm_SCENIC.loom \
		--num_workers 20 


