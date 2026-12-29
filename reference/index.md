# Package index

## General getters

All types of general getters that work across various classes related to
co-expression module detection, graph-based clustering, etc.

- [`get_metadata()`](https://bixverse.github.io/bixverse/reference/get_metadata.md)
  : Return the metadata
- [`get_params()`](https://bixverse.github.io/bixverse/reference/get_params.md)
  [`get_params.LdaResult()`](https://bixverse.github.io/bixverse/reference/get_params.md)
  [`get_params.LdaKSweepResult()`](https://bixverse.github.io/bixverse/reference/get_params.md)
  [`get_params.Hotspot()`](https://bixverse.github.io/bixverse/reference/get_params.md)
  [`get_params.miloR()`](https://bixverse.github.io/bixverse/reference/get_params.md)
  [`get_params.ScenicGrn()`](https://bixverse.github.io/bixverse/reference/get_params.md)
  [`get_params.NmfResult()`](https://bixverse.github.io/bixverse/reference/get_params.md)
  [`get_params.StabilisedNmfResult()`](https://bixverse.github.io/bixverse/reference/get_params.md)
  [`get_params.ConsensusNmfResult()`](https://bixverse.github.io/bixverse/reference/get_params.md)
  [`get_params.DialogueResult()`](https://bixverse.github.io/bixverse/reference/get_params.md)
  [`get_params.ScNebula()`](https://bixverse.github.io/bixverse/reference/get_params.md)
  : Get the parameters that were used.
- [`get_results()`](https://bixverse.github.io/bixverse/reference/get_results.md)
  [`get_results.DialogueResult()`](https://bixverse.github.io/bixverse/reference/get_results.md)
  : Get the final results from the class

## Gene set enrichment helpers

Everything and anything you need to do various types of gene set
enrichments; hypergeometric tests, GSVA, (ss)GSEA, blitzGSEA.

- [`gse_hypergeometric()`](https://bixverse.github.io/bixverse/reference/gse_hypergeometric.md)
  : Gene set enrichment (GSE) based on a hypergeometric test.
- [`gse_hypergeometric_list()`](https://bixverse.github.io/bixverse/reference/gse_hypergeometric_list.md)
  : Gene set enrichment (GSE) based on a hypergeometric test over a
  list.
- [`calc_fgsea()`](https://bixverse.github.io/bixverse/reference/calc_fgsea.md)
  : Bixverse implementation of the fgsea algorithm
- [`calc_fgsea_simple()`](https://bixverse.github.io/bixverse/reference/calc_fgsea_simple.md)
  : Bixverse implementation of the simple fgsea algorithm
- [`calc_blitzgsea()`](https://bixverse.github.io/bixverse/reference/calc_blitzgsea.md)
  : Bixverse implementation of the blitzGSEA algorithm
- [`blitzgsea_calibrate()`](https://bixverse.github.io/bixverse/reference/blitzgsea_calibrate.md)
  : Calibrate the blitzGSEA null model for a signature
- [`calc_lm_activity()`](https://bixverse.github.io/bixverse/reference/calc_lm_activity.md)
  : ULM / MLM activity scores (decoupler-style)
- [`calc_gsea_traditional()`](https://bixverse.github.io/bixverse/reference/calc_gsea_traditional.md)
  : Bixverse implementation of the traditional GSEA algorithm
- [`calc_mitch()`](https://bixverse.github.io/bixverse/reference/calc_mitch.md)
  : Calculate a mitch gene set enrichments on contrast
- [`calc_gsva()`](https://bixverse.github.io/bixverse/reference/calc_gsva.md)
  : Bixverse implementation of GSVA
- [`calc_ssgsea()`](https://bixverse.github.io/bixverse/reference/calc_ssgsea.md)
  : Bixverse implementation of ssGSEA
- [`calc_singscore()`](https://bixverse.github.io/bixverse/reference/calc_singscore.md)
  : Bixverse implementation of singscore (single gene set)
- [`calc_singscore_multi()`](https://bixverse.github.io/bixverse/reference/calc_singscore_multi.md)
  : Bixverse implementation of singscore (multiple gene sets)
- [`calc_singscore_rank()`](https://bixverse.github.io/bixverse/reference/calc_singscore_rank.md)
  : Rank an expression matrix for singscore
- [`params_blitzgsea()`](https://bixverse.github.io/bixverse/reference/params_blitzgsea.md)
  : Wrapper function to generate blitzGSEA parameters
- [`params_gsea()`](https://bixverse.github.io/bixverse/reference/params_gsea.md)
  : Wrapper function to generate GSEA parameters
- [`params_gsva()`](https://bixverse.github.io/bixverse/reference/params_gsva.md)
  : Wrapper function to generate GSVA parameters
- [`params_lm_activity()`](https://bixverse.github.io/bixverse/reference/params_lm_activity.md)
  : Wrapper function to generate ULM / MLM activity parameters
- [`params_ssgsea()`](https://bixverse.github.io/bixverse/reference/params_ssgsea.md)
  : Wrapper function to generate ssGSEA parameters

## Gene Ontology-related gene set enrichment helpers

GSE methods specifically designed with the DAG of the Gene Ontology in
mind, identifying the most relevant Gene Ontology terms.

- [`load_go_human_data()`](https://bixverse.github.io/bixverse/reference/load_go_human_data.md)
  : Get the Gene Ontology data human
- [`get_go_data_human()`](https://bixverse.github.io/bixverse/reference/get_go_data_human.md)
  : Wrapper function to load and process the gene ontology data.
- [`process_go_data()`](https://bixverse.github.io/bixverse/reference/process_go_data.md)
  : Process Gene Ontology data into the right format
- [`GeneOntologyElim()`](https://bixverse.github.io/bixverse/reference/GeneOntologyElim.md)
  : Gene Ontology data
- [`gse_go_elim_method()`](https://bixverse.github.io/bixverse/reference/gse_go_elim_method.md)
  : Run gene ontology enrichment with elimination method.
- [`gse_go_elim_method_list()`](https://bixverse.github.io/bixverse/reference/gse_go_elim_method_list.md)
  : Run gene ontology enrichment with elimination method over a list.
- [`fgsea_go_elim()`](https://bixverse.github.io/bixverse/reference/fgsea_go_elim.md)
  : Run GO enrichment with elimination method over a continuous vectors
- [`fgsea_simple_go_elim()`](https://bixverse.github.io/bixverse/reference/fgsea_simple_go_elim.md)
  : Run GO enrichment with elimination with fgsea simple
- [`simplify_hypergeom_res()`](https://bixverse.github.io/bixverse/reference/simplify_hypergeom_res.md)
  : Simplify gene set results via ontologies

## CisTarget-related helpers

Functions related to CisTarget enrichment.

- [`download_cistarget_hg38()`](https://bixverse.github.io/bixverse/reference/download_cistarget_hg38.md)
  : Download CisTarget reference files for human (hg38)
- [`load_scenic_tfs_hg38()`](https://bixverse.github.io/bixverse/reference/load_scenic_tfs_hg38.md)
  : Load the human (hg38) transcription factor list used by SCENIC
- [`read_motif_annotation_file()`](https://bixverse.github.io/bixverse/reference/read_motif_annotation_file.md)
  : Read in the motif annotation file
- [`read_motif_ranking()`](https://bixverse.github.io/bixverse/reference/read_motif_ranking.md)
  : Read in the motif rankings and transform them into a matrix
- [`run_cistarget()`](https://bixverse.github.io/bixverse/reference/run_cistarget.md)
  : Main function to run CisTarget
- [`params_cistarget()`](https://bixverse.github.io/bixverse/reference/params_cistarget.md)
  : Wrapper function to CisTarget parameters

## Co-expression methods for bulk RNAseq

Methods to identify co-expression modules via correlations or matrix
factorisations.

- [`BulkCoExp()`](https://bixverse.github.io/bixverse/reference/BulkCoExp.md)
  : Bulk RNAseq co-expression modules
- [`preprocess_bulk_coexp()`](https://bixverse.github.io/bixverse/reference/preprocess_bulk_coexp.md)
  : Process the raw data
- [`get_diagnostics()`](https://bixverse.github.io/bixverse/reference/get_diagnostics.md)
  : Get diagnostics from a BulkModuleResult
- [`get_factors()`](https://bixverse.github.io/bixverse/reference/get_factors.md)
  : Get factor matrices from a BulkModuleResult
- [`get_nmf_gene_loadings()`](https://bixverse.github.io/bixverse/reference/get_nmf_gene_loadings.md)
  : Get the NMF gene loadings
- [`get_nmf_modules()`](https://bixverse.github.io/bixverse/reference/get_nmf_modules.md)
  : Get the NMF module membership data.table
- [`get_nmf_sample_activity()`](https://bixverse.github.io/bixverse/reference/get_nmf_sample_activity.md)
  : Get the NMF sample activity
- [`get_nmf_stability()`](https://bixverse.github.io/bixverse/reference/get_nmf_stability.md)
  : Get the multi-run NMF diagnostics
- [`get_c_pca_factors()`](https://bixverse.github.io/bixverse/reference/get_c_pca_factors.md)
  : Get the contrastive PCA factors
- [`get_c_pca_loadings()`](https://bixverse.github.io/bixverse/reference/get_c_pca_loadings.md)
  : Get the contrastive PCA loadings
- [`get_ica_stability_res()`](https://bixverse.github.io/bixverse/reference/get_ica_stability_res.md)
  : Get the ICA component data (stability, convergence, redundancy)
- [`get_grid_search_res()`](https://bixverse.github.io/bixverse/reference/get_grid_search_res.md)
  : Get the grid search results
- [`get_cor_graph()`](https://bixverse.github.io/bixverse/reference/get_cor_graph.md)
  : Get correlation-based graph
- [`get_diffcor_graph()`](https://bixverse.github.io/bixverse/reference/get_diffcor_graph.md)
  : Get differential correlation-based graph
- [`get_epsilon_res()`](https://bixverse.github.io/bixverse/reference/get_epsilon_res.md)
  : Return the epsilon data
- [`get_resolution_res()`](https://bixverse.github.io/bixverse/reference/get_resolution_res.md)
  : Return the resolution results
- [`get_outputs()`](https://bixverse.github.io/bixverse/reference/get_outputs.md)
  : Return the outputs
- [`get_modules()`](https://bixverse.github.io/bixverse/reference/get_modules.md)
  : Get the module membership from a BulkModuleResult
- [`cor_module_check_epsilon()`](https://bixverse.github.io/bixverse/reference/cor_module_check_epsilon.md)
  : Iterate through different epsilon parameters
- [`cor_module_coremo_clustering()`](https://bixverse.github.io/bixverse/reference/cor_module_coremo_clustering.md)
  : Generates CoReMo-based gene modules
- [`cor_module_coremo_cor_sign()`](https://bixverse.github.io/bixverse/reference/cor_module_coremo_cor_sign.md)
  : Split CoReMo modules by correlation sign
- [`cor_module_coremo_eigengene()`](https://bixverse.github.io/bixverse/reference/cor_module_coremo_eigengene.md)
  : Calculate Eigengenes for CoReMo modules
- [`cor_module_coremo_stability()`](https://bixverse.github.io/bixverse/reference/cor_module_coremo_stability.md)
  : Assesses CoReMo-based gene module stability
- [`cor_module_graph_check_res()`](https://bixverse.github.io/bixverse/reference/cor_module_graph_check_res.md)
  : Iterate through Leiden resolutions for graph-based community
  detection.
- [`cor_module_graph_final_modules()`](https://bixverse.github.io/bixverse/reference/cor_module_graph_final_modules.md)
  : Identify correlation-based gene modules via graphs
- [`cor_module_processing()`](https://bixverse.github.io/bixverse/reference/cor_module_processing.md)
  : Prepare correlation-based module detection
- [`cor_module_tom()`](https://bixverse.github.io/bixverse/reference/cor_module_tom.md)
  : Update the correlation matrix to a TOM
- [`diffcor_module_processing()`](https://bixverse.github.io/bixverse/reference/diffcor_module_processing.md)
  : Prepare differential correlation-based module detection
- [`contrastive_pca_processing()`](https://bixverse.github.io/bixverse/reference/contrastive_pca_processing.md)
  : Prepare class for contrastive PCA
- [`c_pca_plot_alphas()`](https://bixverse.github.io/bixverse/reference/c_pca_plot_alphas.md)
  : Plot various alphas for the contrastive PCA
- [`contrastive_pca()`](https://bixverse.github.io/bixverse/reference/contrastive_pca.md)
  : Apply contrastive PCA.
- [`dgrdl_grid_search()`](https://bixverse.github.io/bixverse/reference/dgrdl_grid_search.md)
  : Grid search over DGRDL parameters
- [`dgrdl_result()`](https://bixverse.github.io/bixverse/reference/dgrdl_result.md)
  : Run DGRDL with the specified parameters
- [`ica_evaluate_comp()`](https://bixverse.github.io/bixverse/reference/ica_evaluate_comp.md)
  : Iterate over different ncomp parameters for ICA
- [`ica_optimal_ncomp()`](https://bixverse.github.io/bixverse/reference/ica_optimal_ncomp.md)
  : Identify stability inflection point
- [`ica_processing()`](https://bixverse.github.io/bixverse/reference/ica_processing.md)
  : Prepare class for ICA
- [`ica_stabilised_results()`](https://bixverse.github.io/bixverse/reference/ica_stabilised_results.md)
  : Run stabilised ICA with a given number of components
- [`nmf_bulk()`](https://bixverse.github.io/bixverse/reference/nmf_bulk.md)
  : Run non-negative matrix factorisation on a BulkCoExp
- [`stabilised_nmf_bulk()`](https://bixverse.github.io/bixverse/reference/stabilised_nmf_bulk.md)
  : Run stabilised (multi-restart) NMF on a BulkCoExp
- [`consensus_nmf_bulk()`](https://bixverse.github.io/bixverse/reference/consensus_nmf_bulk.md)
  : Run consensus NMF on a BulkCoExp
- [`nmf_k_sweep_bulk()`](https://bixverse.github.io/bixverse/reference/nmf_k_sweep_bulk.md)
  : Sweep k for consensus NMF on a BulkCoExp
- [`modules_from_loadings()`](https://bixverse.github.io/bixverse/reference/modules_from_loadings.md)
  : Derive sparse module membership from a loading matrix
- [`params_cor_graph()`](https://bixverse.github.io/bixverse/reference/params_cor_graph.md)
  : Wrapper function for graph generation
- [`params_coremo()`](https://bixverse.github.io/bixverse/reference/params_coremo.md)
  : Wrapper function to generate CoReMo parameters
- [`params_dgrdl()`](https://bixverse.github.io/bixverse/reference/params_dgrdl.md)
  : Wrapper function to generate DGRDL parameters
- [`params_module_membership()`](https://bixverse.github.io/bixverse/reference/params_module_membership.md)
  : Wrapper function to generate module membership parameters
- [`params_ica_general()`](https://bixverse.github.io/bixverse/reference/params_ica_general.md)
  : Wrapper function for standard ICA parameters
- [`params_ica_ncomp()`](https://bixverse.github.io/bixverse/reference/params_ica_ncomp.md)
  : Wrapper function for ICA ncomp iterations
- [`params_ica_randomisation()`](https://bixverse.github.io/bixverse/reference/params_ica_randomisation.md)
  : Wrapper function for ICA randomisation

## Helpers for differential gene expression

Methods to help out with differential gene expression analyses in a
structured way. Useful when you have to analyse 10’s to 100’s of
differential gene expression results.

- [`BulkDge()`](https://bixverse.github.io/bixverse/reference/BulkDge.md)
  : Bulk RNAseq differential gene expression class
- [`add_new_metadata()`](https://bixverse.github.io/bixverse/reference/add_new_metadata.md)
  : Replace the meta data
- [`change_gene_identifier()`](https://bixverse.github.io/bixverse/reference/change_gene_identifier.md)
  : Change the primary gene identifier of BulkDge
- [`update_metadata_values()`](https://bixverse.github.io/bixverse/reference/update_metadata_values.md)
  : Replace values in a metadata column
- [`fix_meta_data_column()`](https://bixverse.github.io/bixverse/reference/fix_meta_data_column.md)
  : Helper to fix meta-data columns to be R conform
- [`remove_samples()`](https://bixverse.github.io/bixverse/reference/remove_samples.md)
  : Remove samples from object
- [`qc_bulk_dge()`](https://bixverse.github.io/bixverse/reference/qc_bulk_dge.md)
  : QC on the bulk dge data
- [`preprocess_bulk_dge()`](https://bixverse.github.io/bixverse/reference/preprocess_bulk_dge.md)
  : QC on the bulk dge data (DEPRECATED!)
- [`normalise_bulk_dge()`](https://bixverse.github.io/bixverse/reference/normalise_bulk_dge.md)
  : Normalise the count data for DGE.
- [`batch_correction_bulk_dge()`](https://bixverse.github.io/bixverse/reference/batch_correction_bulk_dge.md)
  : Run a linear batch correction
- [`bulk_dge_from_h5ad()`](https://bixverse.github.io/bixverse/reference/bulk_dge_from_h5ad.md)
  : Wrapper function to generate BulkDge object from h5ad
- [`calculate_dge_hedges()`](https://bixverse.github.io/bixverse/reference/calculate_dge_hedges.md)
  : Calculates the Hedge's G effect size
- [`calculate_all_dges()`](https://bixverse.github.io/bixverse/reference/calculate_all_dges.md)
  : Calculate all possible DGE variants (DEPRECATED!)
- [`calculate_dge_limma()`](https://bixverse.github.io/bixverse/reference/calculate_dge_limma.md)
  : Calculates the Limma Voom DGE
- [`calculate_pca_bulk_dge()`](https://bixverse.github.io/bixverse/reference/calculate_pca_bulk_dge.md)
  : Calculate PCA on the expression.
- [`calculate_rpkm()`](https://bixverse.github.io/bixverse/reference/calculate_rpkm.md)
  : RPKM calculation
- [`calculate_tpm()`](https://bixverse.github.io/bixverse/reference/calculate_tpm.md)
  : TPM calculation
- [`run_limma_voom()`](https://bixverse.github.io/bixverse/reference/run_limma_voom.md)
  : Wrapper for a Limma Voom analysis
- [`run_edger_ql()`](https://bixverse.github.io/bixverse/reference/run_edger_ql.md)
  : Run the edgeR quasi-likelihood workflow
- [`pseudobulk_dge_sc()`](https://bixverse.github.io/bixverse/reference/pseudobulk_dge_sc.md)
  : Run the edgeR quasi-likelihood workflow on pseudo-bulked single
  cells
- [`params_edger_ql()`](https://bixverse.github.io/bixverse/reference/params_edger_ql.md)
  : Wrapper function for parameters for the edgeR quasi-likelihood
  workflow
- [`params_edger_binomial()`](https://bixverse.github.io/bixverse/reference/params_edger_binomial.md)
  : Wrapper function for parameters for the edgeR quasi-binomial test
- [`params_limma_voom()`](https://bixverse.github.io/bixverse/reference/params_limma_voom.md)
  : Wrapper function for parameters for the limma-voom workflow
- [`hedges_g_dge()`](https://bixverse.github.io/bixverse/reference/hedges_g_dge.md)
  : Calculate the effect size
- [`get_dge_effect_sizes()`](https://bixverse.github.io/bixverse/reference/get_dge_effect_sizes.md)
  : Return the effect size results
- [`get_dge_limma_voom()`](https://bixverse.github.io/bixverse/reference/get_dge_limma_voom.md)
  : Return the Limma Voom results
- [`get_dge_list()`](https://bixverse.github.io/bixverse/reference/get_dge_list.md)
  : Return the DGEList
- [`get_dge_qc_plot()`](https://bixverse.github.io/bixverse/reference/get_dge_qc_plot.md)
  : Return QC plots
- [`get_fpkm_counts()`](https://bixverse.github.io/bixverse/reference/get_fpkm_counts.md)
  : Return the FPKM-normalised counts
- [`get_gene_lengths()`](https://bixverse.github.io/bixverse/reference/get_gene_lengths.md)
  : Get the gene lengths
- [`get_tpm_counts()`](https://bixverse.github.io/bixverse/reference/get_tpm_counts.md)
  : Return the TPM-normalised counts

## Biomedical ontologies

For dealing with ontologies and calculating (semantic) similarities in
disease, phenotype or gene ontologies.

- [`OntologySim()`](https://bixverse.github.io/bixverse/reference/OntologySim.md)
  : OntologySim class
- [`pre_process_sim_onto()`](https://bixverse.github.io/bixverse/reference/pre_process_sim_onto.md)
  : Pre-process data for subsequent ontology similarity
- [`calculate_information_content()`](https://bixverse.github.io/bixverse/reference/calculate_information_content.md)
  : Calculate the information content for each ontology term
- [`calculate_semantic_sim()`](https://bixverse.github.io/bixverse/reference/calculate_semantic_sim.md)
  : Calculate the Resnik or Lin semantic similarity
- [`calculate_semantic_sim_mat()`](https://bixverse.github.io/bixverse/reference/calculate_semantic_sim_mat.md)
  : Calculate the Resnik or Lin semantic similarity matrix
- [`calculate_semantic_sim_onto()`](https://bixverse.github.io/bixverse/reference/calculate_semantic_sim_onto.md)
  : Calculate the Resnik or Lin semantic similarity for an ontology.
- [`calculate_wang_sim()`](https://bixverse.github.io/bixverse/reference/calculate_wang_sim.md)
  : Calculate the Wang similarities between terms
- [`calculate_wang_sim_mat()`](https://bixverse.github.io/bixverse/reference/calculate_wang_sim_mat.md)
  : Calculate the Wang similarity matrix
- [`calculate_wang_sim_onto()`](https://bixverse.github.io/bixverse/reference/calculate_wang_sim_onto.md)
  : Calculate the Wang similarity for an ontology.
- [`filter_similarities()`](https://bixverse.github.io/bixverse/reference/filter_similarities.md)
  : Filter the calculated similarities
- [`calculate_critical_value()`](https://bixverse.github.io/bixverse/reference/calculate_critical_value.md)
  : Calculates the critical value
- [`get_sim_matrix()`](https://bixverse.github.io/bixverse/reference/get_sim_matrix.md)
  : Get the similarity matrix
- [`get_ontology_ancestry()`](https://bixverse.github.io/bixverse/reference/get_ontology_ancestry.md)
  : Return ancestry terms from an ontology

## Helpers for graph-based analysis

Different methods working on graphs; diffuse information over a network
and identify communities, generate reciprocal best hit graphs from
correlations or set similarities, fuse networks together via similarity
network fusion.

- [`NetworkDiffusions()`](https://bixverse.github.io/bixverse/reference/NetworkDiffusions.md)
  : Network diffusion class
- [`calculate_diffusion_auc()`](https://bixverse.github.io/bixverse/reference/calculate_diffusion_auc.md)
  : Calculate the AUROC for a diffusion score
- [`community_detection()`](https://bixverse.github.io/bixverse/reference/community_detection.md)
  : Identify privileged communities based on a given diffusion vector
- [`constrained_page_rank()`](https://bixverse.github.io/bixverse/reference/constrained_page_rank.md)
  : Constrained personalised page rank
- [`constrained_page_rank_ls()`](https://bixverse.github.io/bixverse/reference/constrained_page_rank_ls.md)
  : Constrained personalised page rank over a list
- [`leiden_clustering()`](https://bixverse.github.io/bixverse/reference/leiden_clustering.md)
  : Leiden or Louvain community detection
- [`diffuse_seed_nodes()`](https://bixverse.github.io/bixverse/reference/diffuse_seed_nodes.md)
  : Diffuse seed genes over a network
- [`permute_seed_nodes()`](https://bixverse.github.io/bixverse/reference/permute_seed_nodes.md)
  : Generate permuation scores for the diffusion
- [`get_diffusion_perms()`](https://bixverse.github.io/bixverse/reference/get_diffusion_perms.md)
  : Get the diffusion permutations
- [`generate_personalisation_vec()`](https://bixverse.github.io/bixverse/reference/generate_personalisation_vec.md)
  : Helper function to create personalisation vectors
- [`tied_diffusion()`](https://bixverse.github.io/bixverse/reference/tied_diffusion.md)
  : Diffuse seed genes in a tied manner over a network
- [`RbhGraph()`](https://bixverse.github.io/bixverse/reference/RbhGraph.md)
  : Reciprocal best hit graph
- [`find_rbh_communities()`](https://bixverse.github.io/bixverse/reference/find_rbh_communities.md)
  : Find RBH communities
- [`generate_rbh_graph()`](https://bixverse.github.io/bixverse/reference/generate_rbh_graph.md)
  : Generate an RBH graph.
- [`get_diffusion_vector()`](https://bixverse.github.io/bixverse/reference/get_diffusion_vector.md)
  : Get the diffusion vector
- [`get_rbh_res()`](https://bixverse.github.io/bixverse/reference/get_rbh_res.md)
  : Get the RBH results
- [`SimilarityNetworkFusion()`](https://bixverse.github.io/bixverse/reference/SimilarityNetworkFusion.md)
  : Similarity network fusion
- [`add_snf_data_modality()`](https://bixverse.github.io/bixverse/reference/add_snf_data_modality.md)
  : Add a data modality for SNF generation
- [`get_snf_params()`](https://bixverse.github.io/bixverse/reference/get_snf_params.md)
  : Get the SNF params
- [`get_snf_final_mat()`](https://bixverse.github.io/bixverse/reference/get_snf_final_mat.md)
  : Get the final SNF matrix
- [`get_snf_adjcacency_mat()`](https://bixverse.github.io/bixverse/reference/get_snf_adjcacency_mat.md)
  : Get an individual affinity matrix
- [`params_graph_resolution()`](https://bixverse.github.io/bixverse/reference/params_graph_resolution.md)
  : Wrapper function to generate resolution parameters for Leiden or
  Louvain clustering.
- [`run_snf()`](https://bixverse.github.io/bixverse/reference/run_snf.md)
  : Run the SNF algorithm
- [`params_community_detection()`](https://bixverse.github.io/bixverse/reference/params_community_detection.md)
  : Wrapper function to generate community detection parameters
- [`params_snf()`](https://bixverse.github.io/bixverse/reference/params_snf.md)
  : Wrapper function to generate SNF parameters

## Single cell class and getters

THE single cell class with a large number of getters.

- [`SingleCells()`](https://bixverse.github.io/bixverse/reference/SingleCells.md)
  : bixverse SingleCells class
- [`SingleCellCountData`](https://bixverse.github.io/bixverse/reference/SingleCellCountData.md)
  [`$.SingleCellCountData`](https://bixverse.github.io/bixverse/reference/SingleCellCountData.md)
  **\[experimental\]** : Single cell count data handler
- [`add_sc_new_obs()`](https://bixverse.github.io/bixverse/reference/add_sc_new_obs.md)
  : Add an obs table derived from a method to the SingleCells.
- [`get_sc_obs()`](https://bixverse.github.io/bixverse/reference/get_sc_obs.md)
  : Getter the obs table
- [`get_sc_var()`](https://bixverse.github.io/bixverse/reference/get_sc_var.md)
  : Getter the var table
- [`get_sc_counts()`](https://bixverse.github.io/bixverse/reference/get_sc_counts.md)
  : Getter the counts
- [`get_available_embeddings()`](https://bixverse.github.io/bixverse/reference/get_available_embeddings.md)
  : Get the available embeddings
- [`get_cell_indices()`](https://bixverse.github.io/bixverse/reference/get_cell_indices.md)
  : Get the index position for a gene
- [`get_cell_names()`](https://bixverse.github.io/bixverse/reference/get_cell_names.md)
  : Get the cell names
- [`get_cells_to_keep()`](https://bixverse.github.io/bixverse/reference/get_cells_to_keep.md)
  : Get the cells to keep
- [`reset_cells_to_keep()`](https://bixverse.github.io/bixverse/reference/reset_cells_to_keep.md)
  : Reset the cells to keep
- [`get_sc_cache_status()`](https://bixverse.github.io/bixverse/reference/get_sc_cache_status.md)
  : Status of everything held in a single cell object's caches
- [`check_sc_state()`](https://bixverse.github.io/bixverse/reference/check_sc_state.md)
  : Check that cached artefacts still match the object's state
- [`assert_sc_state()`](https://bixverse.github.io/bixverse/reference/assert_sc_state.md)
  : Assert that cached artefacts still match the object's state
- [`get_embedding()`](https://bixverse.github.io/bixverse/reference/get_embedding.md)
  : Get the embedding
- [`get_gene_indices()`](https://bixverse.github.io/bixverse/reference/get_gene_indices.md)
  : Get the index position for a gene
- [`get_gene_names()`](https://bixverse.github.io/bixverse/reference/get_gene_names.md)
  : Get the gene names
- [`get_cell_info()`](https://bixverse.github.io/bixverse/reference/get_cell_info.md)
  : Get the cell idx (R-based) and cell names
- [`get_hvg()`](https://bixverse.github.io/bixverse/reference/get_hvg.md)
  : Get the HVG
- [`get_knn_mat()`](https://bixverse.github.io/bixverse/reference/get_knn_mat.md)
  : Get the KNN matrix
- [`get_knn_obj()`](https://bixverse.github.io/bixverse/reference/get_knn_obj.md)
  : Get the KNN object
- [`get_magic()`](https://bixverse.github.io/bixverse/reference/get_magic.md)
  : Get the MAGIC imputed layer
- [`set_magic()`](https://bixverse.github.io/bixverse/reference/set_magic.md)
  : Set/add the MAGIC imputed layer
- [`remove_magic()`](https://bixverse.github.io/bixverse/reference/remove_magic.md)
  : Remove the MAGIC imputed layer
- [`get_pca_singular_val()`](https://bixverse.github.io/bixverse/reference/get_pca_singular_val.md)
  : Get the PCA singular values
- [`get_pca_loadings()`](https://bixverse.github.io/bixverse/reference/get_pca_loadings.md)
  : Get the PCA loadings
- [`get_pca_factors()`](https://bixverse.github.io/bixverse/reference/get_pca_factors.md)
  : Get the PCA factors
- [`get_connectivities()`](https://bixverse.github.io/bixverse/reference/get_connectivities.md)
  : Get the neighbour graph
- [`as_sc_connectivity()`](https://bixverse.github.io/bixverse/reference/as_sc_connectivity.md)
  : Convert a graph into a SingleCellConnectivity
- [`as_igraph()`](https://bixverse.github.io/bixverse/reference/as_igraph.md)
  : Convert a graph to igraph
- [`to_bytes()`](https://bixverse.github.io/bixverse/reference/to_bytes.md)
  : Serialise an object to bytes
- [`from_bytes()`](https://bixverse.github.io/bixverse/reference/from_bytes.md)
  : Read a SingleCellConnectivity back from bytes
- [`get_gene_names_from_idx()`](https://bixverse.github.io/bixverse/reference/get_gene_names_from_idx.md)
  : Get the gene names based on the gene idx
- [`get_sc_available_features()`](https://bixverse.github.io/bixverse/reference/get_sc_available_features.md)
  : Returns the available features for single cell applications
- [`setnames_sc()`](https://bixverse.github.io/bixverse/reference/setnames_sc.md)
  : Rename columns in the obs or var table
- [`set_sc_new_obs_col()`](https://bixverse.github.io/bixverse/reference/set_sc_new_obs_col.md)
  : Add a new column to the obs table
- [`set_sc_new_obs_col_multiple()`](https://bixverse.github.io/bixverse/reference/set_sc_new_obs_col_multiple.md)
  : Add multiple new columns to the obs table
- [`set_sc_new_var_cols()`](https://bixverse.github.io/bixverse/reference/set_sc_new_var_cols.md)
  : Add a new column to the var table
- [`drop_cols_sc()`](https://bixverse.github.io/bixverse/reference/drop_cols_sc.md)
  : Drop columns from the obs or var table

## Single cell subsets and pipelines

Sub-clustering a group of cells and running the same chain per group.

- [`SingleCellsSubset()`](https://bixverse.github.io/bixverse/reference/SingleCellsSubset.md)
  : bixverse single cell subset class

- [`merge_subset_obs()`](https://bixverse.github.io/bixverse/reference/merge_subset_obs.md)
  : Merge obs columns from subsets back into the parent object

- [`sc_pipeline()`](https://bixverse.github.io/bixverse/reference/sc_pipeline.md)
  : Construct an empty single cell pipeline

- [`` `%>>%` ``](https://bixverse.github.io/bixverse/reference/grapes-greater-than-greater-than-grapes.md)
  : Append a step to a pipeline

- [`apply_pipeline()`](https://bixverse.github.io/bixverse/reference/apply_pipeline.md)
  : Apply a pipeline to a single cell object

- [`apply_pipeline_per_group()`](https://bixverse.github.io/bixverse/reference/apply_pipeline_per_group.md)
  :

  Apply a pipeline independently to each group of a `SingleCells` object

- [`validate_pipeline()`](https://bixverse.github.io/bixverse/reference/validate_pipeline.md)
  : Check that a pipeline can run on a given class

- [`meta_cells_per_group()`](https://bixverse.github.io/bixverse/reference/meta_cells_per_group.md)
  : Generate source-pure meta cells and merge them

- [`step_hvg_sc()`](https://bixverse.github.io/bixverse/reference/step_hvg_sc.md)
  : Pipeline step: identify highly variable genes

- [`step_pca_sc()`](https://bixverse.github.io/bixverse/reference/step_pca_sc.md)
  : Pipeline step: PCA

- [`step_neighbours_sc()`](https://bixverse.github.io/bixverse/reference/step_neighbours_sc.md)
  : Pipeline step: nearest neighbours

- [`step_clusters_sc()`](https://bixverse.github.io/bixverse/reference/step_clusters_sc.md)
  : Pipeline step: graph-based clustering

- [`step_bbknn_sc()`](https://bixverse.github.io/bixverse/reference/step_bbknn_sc.md)
  : Pipeline step: BBKNN batch correction

- [`step_fast_mnn_sc()`](https://bixverse.github.io/bixverse/reference/step_fast_mnn_sc.md)
  : Pipeline step: fastMNN batch correction

- [`step_harmony_sc()`](https://bixverse.github.io/bixverse/reference/step_harmony_sc.md)
  : Pipeline step: Harmony batch correction

- [`step_harmony_v1_sc()`](https://bixverse.github.io/bixverse/reference/step_harmony_v1_sc.md)
  : Pipeline step: Harmony v1 batch correction

- [`step_metacells_sc()`](https://bixverse.github.io/bixverse/reference/step_metacells_sc.md)
  : Pipeline step: generate meta cells

## Single cell class for multi-modal data and getters

This version allows you to also work ADT counts

- [`SingleCellsMultiModal()`](https://bixverse.github.io/bixverse/reference/SingleCellsMultiModal.md)
  : bixverse SingleCells (multi modal) class

- [`new_adt_counts_clr()`](https://bixverse.github.io/bixverse/reference/new_adt_counts_clr.md)
  :

  Generates a new `ADTCounts` class

- [`new_adt_counts_dsb()`](https://bixverse.github.io/bixverse/reference/new_adt_counts_dsb.md)
  :

  Generates a new `ADTCounts` class via DSB normalisation

- [`add_adt_counts_sc()`](https://bixverse.github.io/bixverse/reference/add_adt_counts_sc.md)
  :

  Add ADT counts to `SingleCellsMultiModal`

- [`detect_adt_isotypes()`](https://bixverse.github.io/bixverse/reference/detect_adt_isotypes.md)
  : Detect likely isotype-control features by name pattern

- [`get_adt_feature_info()`](https://bixverse.github.io/bixverse/reference/get_adt_feature_info.md)
  : Get the ADT feature info

- [`get_adt_names()`](https://bixverse.github.io/bixverse/reference/get_adt_names.md)
  : Get the ADT feature names

- [`get_adt_sample_info()`](https://bixverse.github.io/bixverse/reference/get_adt_sample_info.md)
  : Get the ADT sample info

- [`get_wnn_weights()`](https://bixverse.github.io/bixverse/reference/get_wnn_weights.md)
  : Get the modality weights of a WNN integration

- [`params_sc_dsb()`](https://bixverse.github.io/bixverse/reference/params_sc_dsb.md)
  : Default parameters for DSB ADT normalisation

- [`read_multi_tenx_h5_adt()`](https://bixverse.github.io/bixverse/reference/read_multi_tenx_h5_adt.md)
  : Read in 10x h5 ADT data from multiple files

- [`read_tenx_h5_adt()`](https://bixverse.github.io/bixverse/reference/read_tenx_h5_adt.md)
  : Read in 10x h5 ADT data

- [`remove_adt_isotypes()`](https://bixverse.github.io/bixverse/reference/remove_adt_isotypes.md)
  : Return the ADT feature names removing the isotypes

## Meta cell-related generation, classes and methods

Generating meta cells.

- [`MetaCells()`](https://bixverse.github.io/bixverse/reference/MetaCells.md)
  : bixverse meta cell class

- [`calc_diffusion_coordinates()`](https://bixverse.github.io/bixverse/reference/calc_diffusion_coordinates.md)
  : Calculate diffusion coordinates

- [`calc_manifold_metrics()`](https://bixverse.github.io/bixverse/reference/calc_manifold_metrics.md)
  : Calculate manifold metrics

- [`calc_meta_cell_compactness()`](https://bixverse.github.io/bixverse/reference/calc_meta_cell_compactness.md)
  : Meta cell compactness in a diffusion map

- [`calc_meta_cell_separation()`](https://bixverse.github.io/bixverse/reference/calc_meta_cell_separation.md)
  : Meta cell separation in a diffusion map

- [`calc_meta_cell_purity()`](https://bixverse.github.io/bixverse/reference/calc_meta_cell_purity.md)
  : Calculate meta cell purity

- [`get_meta_cell_purity()`](https://bixverse.github.io/bixverse/reference/get_meta_cell_purity.md)
  : Calculate meta cell purity without mutating object state

- [`generate_supercells_sc()`](https://bixverse.github.io/bixverse/reference/generate_supercells_sc.md)
  :

  Generate SuperCells and return a `MetaCells` object

- [`generate_bt_meta_cells_sc()`](https://bixverse.github.io/bixverse/reference/generate_bt_meta_cells_sc.md)
  :

  Generate meta cells based on hdWGCNA and return a `MetaCells` object

- [`generate_seacells_sc()`](https://bixverse.github.io/bixverse/reference/generate_seacells_sc.md)
  :

  Generate meta cells based on SEACells and return a `MetaCells` object

- [`generate_metacells2_sc()`](https://bixverse.github.io/bixverse/reference/generate_metacells2_sc.md)
  : Generate meta cells via MetaCells2 (divide and conquer)

- [`merge_meta_cells()`](https://bixverse.github.io/bixverse/reference/merge_meta_cells.md)
  : Merge meta cell objects into one

- [`save_meta_cells()`](https://bixverse.github.io/bixverse/reference/save_meta_cells.md)
  : Save meta cells to disk

- [`load_meta_cells()`](https://bixverse.github.io/bixverse/reference/load_meta_cells.md)
  : Load meta cells from disk

- [`nebula_mc()`](https://bixverse.github.io/bixverse/reference/nebula_mc.md)
  : Run NEBULA on meta cells

- [`params_sc_supercell()`](https://bixverse.github.io/bixverse/reference/params_sc_supercell.md)
  : Wrapper function for parameters for SuperCell generation

- [`params_sc_bt_metacells()`](https://bixverse.github.io/bixverse/reference/params_sc_bt_metacells.md)
  : Wrapper function for parameters for bootstrapped meta cell
  generation

- [`params_sc_seacells()`](https://bixverse.github.io/bixverse/reference/params_sc_seacells.md)
  : Wrapper function for the SEACells parameters

- [`params_sc_metacells2()`](https://bixverse.github.io/bixverse/reference/params_sc_metacells2.md)
  : Wrapper function for the MetaCells2 per-pile parameters

- [`params_sc_metacells2_dac()`](https://bixverse.github.io/bixverse/reference/params_sc_metacells2_dac.md)
  : Wrapper function for the MetaCells2 divide and conquer parameters

## Single cell i/o

I/O functions for single cell. Load in h5ad, mtx, Seurat or R data into
Rust and the DuckDB supporting the metadata.

- [`get_cell_ranger_params()`](https://bixverse.github.io/bixverse/reference/get_cell_ranger_params.md)
  : Helper to generate cell ranger input parameters

- [`get_h5ad_dimensions()`](https://bixverse.github.io/bixverse/reference/get_h5ad_dimensions.md)
  : Helper function to get the dimensions and storage format

- [`prescan_h5ad_files()`](https://bixverse.github.io/bixverse/reference/prescan_h5ad_files.md)
  : Pre-scan multiple h5ad files for multi-sample loading

- [`prescan_mtx_dirs()`](https://bixverse.github.io/bixverse/reference/prescan_mtx_dirs.md)
  : Prescan multiple mtx directories for a multi-load

- [`prescan_tenx_h5_files()`](https://bixverse.github.io/bixverse/reference/prescan_tenx_h5_files.md)
  : Pre-scan multiple 10x CellRanger h5 files for multi-sample loading

- [`read_tenx_h5_metadata()`](https://bixverse.github.io/bixverse/reference/read_tenx_h5_metadata.md)
  : Read barcode and feature tables and metadata from a 10x h5 file

- [`load_existing()`](https://bixverse.github.io/bixverse/reference/load_existing.md)
  : Load an existing SingleCells from disk

- [`load_h5ad()`](https://bixverse.github.io/bixverse/reference/load_h5ad.md)
  :

  Load in h5ad to `SingleCells`

- [`load_h5ad_norm()`](https://bixverse.github.io/bixverse/reference/load_h5ad_norm.md)
  :

  Load in h5ad with normalised counts to `SingleCells`

- [`load_mtx()`](https://bixverse.github.io/bixverse/reference/load_mtx.md)
  :

  Load in mtx/plain text files to `SingleCells`

- [`load_multi_mtx()`](https://bixverse.github.io/bixverse/reference/load_multi_mtx.md)
  :

  Load multiple mtx directories into a single `SingleCells`

- [`load_multi_h5ad()`](https://bixverse.github.io/bixverse/reference/load_multi_h5ad.md)
  :

  Load multiple h5ad files into a single `SingleCells`

- [`stream_h5ad()`](https://bixverse.github.io/bixverse/reference/stream_h5ad.md)
  :

  Stream in h5ad to `SingleCells` (alias)

- [`load_r_data()`](https://bixverse.github.io/bixverse/reference/load_r_data.md)
  : Load in data directly from R objects.

- [`load_seurat()`](https://bixverse.github.io/bixverse/reference/load_seurat.md)
  :

  Load in Seurat to `SingleCells`

- [`load_sce()`](https://bixverse.github.io/bixverse/reference/load_sce.md)
  :

  Load in data from a `SingleCellExperiment`

- [`load_tenx_h5()`](https://bixverse.github.io/bixverse/reference/load_tenx_h5.md)
  :

  Load in a 10x CellRanger h5 file to `SingleCells`

- [`load_multi_tenx_h5()`](https://bixverse.github.io/bixverse/reference/load_multi_tenx_h5.md)
  :

  Load multiple 10x CellRanger h5 files into a single `SingleCells`

- [`read_h5ad_metadata()`](https://bixverse.github.io/bixverse/reference/read_h5ad_metadata.md)
  : Read obs and var tables and metadata from an h5ad file

- [`read_h5ad_x_summary()`](https://bixverse.github.io/bixverse/reference/read_h5ad_x_summary.md)
  : Read summary statistics from the X slot of an h5ad file

- [`save_h5ad()`](https://bixverse.github.io/bixverse/reference/save_h5ad.md)
  :

  Write a `SingleCells` object to h5ad

- [`save_zarr()`](https://bixverse.github.io/bixverse/reference/save_zarr.md)
  :

  Write a `SingleCells` object to an AnnData Zarr store

- [`write_tenx_h5_sc()`](https://bixverse.github.io/bixverse/reference/write_tenx_h5_sc.md)
  : Helper function to write data to a 10x CellRanger-style h5 file

- [`save_sc_exp_to_disk()`](https://bixverse.github.io/bixverse/reference/save_sc_exp_to_disk.md)
  : Save memory-bound data to disk

- [`archive_sc_exp()`](https://bixverse.github.io/bixverse/reference/archive_sc_exp.md)
  : Archive the on-disk counts for cold storage

- [`upgrade_sc_store()`](https://bixverse.github.io/bixverse/reference/upgrade_sc_store.md)
  : Upgrade the on-disk counts to the v5 file format

- [`merge_sc_experiments()`](https://bixverse.github.io/bixverse/reference/merge_sc_experiments.md)
  :

  Merge multiple `SingleCells` experiments into one

- [`params_sc_min_quality()`](https://bixverse.github.io/bixverse/reference/params_sc_min_quality.md)
  : Wrapper function to generate QC metric params for single cell

- [`params_sc_mtx_io()`](https://bixverse.github.io/bixverse/reference/params_sc_mtx_io.md)
  : Wrapper function to provide data for mtx-based loading

## Single cell processing

Helpers to process single cell data. Doublet detection, proportions of
gene sets, HVG (batch-aware), PCA and batch corrections.

- [`scrublet_sc()`](https://bixverse.github.io/bixverse/reference/scrublet_sc.md)
  : Doublet detection with Scrublet
- [`call_doublets_manual()`](https://bixverse.github.io/bixverse/reference/call_doublets_manual.md)
  : Manually readjust Scrublet doublet call thresholds
- [`doublet_detection_boost_sc()`](https://bixverse.github.io/bixverse/reference/doublet_detection_boost_sc.md)
  : Doublet detection with boosted doublet classification
- [`scdblfinder_sc()`](https://bixverse.github.io/bixverse/reference/scdblfinder_sc.md)
  : Run scDblFinder doublet detection on a SingleCells object
- [`gene_set_proportions_sc()`](https://bixverse.github.io/bixverse/reference/gene_set_proportions_sc.md)
  : Calculate the proportions of reads for specific gene sets
- [`cellsweep_sc()`](https://bixverse.github.io/bixverse/reference/cellsweep_sc.md)
  : Remove ambient and bulk contamination with CellSweep
- [`per_cell_qc_outlier()`](https://bixverse.github.io/bixverse/reference/per_cell_qc_outlier.md)
  : Use MAD outlier detection on per-cell QC metrics
- [`run_cell_qc()`](https://bixverse.github.io/bixverse/reference/run_cell_qc.md)
  : Run outlier detection on per-cell QC metrics
- [`run_cell_qc_fixed()`](https://bixverse.github.io/bixverse/reference/run_cell_qc_fixed.md)
  : Fixed-threshold cell QC
- [`rescue_cells()`](https://bixverse.github.io/bixverse/reference/rescue_cells.md)
  : Rescue MAD-flagged cells that fall within safe bounds
- [`flag_cells()`](https://bixverse.github.io/bixverse/reference/flag_cells.md)
  : Add hard-threshold flags to a CellQc object
- [`find_hvg_sc()`](https://bixverse.github.io/bixverse/reference/find_hvg_sc.md)
  : Identify HVGs
- [`find_hvg_batch_aware_sc()`](https://bixverse.github.io/bixverse/reference/find_hvg_batch_aware_sc.md)
  : Identify HVGs (batch aware)
- [`get_hvg_data_sc()`](https://bixverse.github.io/bixverse/reference/get_hvg_data_sc.md)
  : Identify HVGs without mutating object state
- [`calculate_pca_sc()`](https://bixverse.github.io/bixverse/reference/calculate_pca_sc.md)
  : Run PCA for single cell
- [`fit_residuals_sc()`](https://bixverse.github.io/bixverse/reference/fit_residuals_sc.md)
  : Fit a residual model for single cell data
- [`sct_corrected_counts_sc()`](https://bixverse.github.io/bixverse/reference/sct_corrected_counts_sc.md)
  : Write scTransform-corrected counts to a new store
- [`get_residual_fit()`](https://bixverse.github.io/bixverse/reference/get_residual_fit.md)
  : Get the fitted residual model
- [`set_residual_fit()`](https://bixverse.github.io/bixverse/reference/set_residual_fit.md)
  : Set/add the fitted residual model
- [`remove_residual_fit()`](https://bixverse.github.io/bixverse/reference/remove_residual_fit.md)
  : Remove the fitted residual model
- [`generate_sc_knn()`](https://bixverse.github.io/bixverse/reference/generate_sc_knn.md)
  : Generate a new SingleCellNearestNeighbour from data
- [`find_neighbours_sc()`](https://bixverse.github.io/bixverse/reference/find_neighbours_sc.md)
  : Find the neighbours for single cell.
- [`run_magic_sc()`](https://bixverse.github.io/bixverse/reference/run_magic_sc.md)
  : Impute a subset of genes with MAGIC
- [`top_genes_perc_sc()`](https://bixverse.github.io/bixverse/reference/top_genes_perc_sc.md)
  : Calculate the proportions of reads for the Top N genes
- [`params_sc_magic()`](https://bixverse.github.io/bixverse/reference/params_sc_magic.md)
  : Wrapper function for MAGIC imputation parameters
- [`params_sc_cellsweep()`](https://bixverse.github.io/bixverse/reference/params_sc_cellsweep.md)
  : Default parameters for CellSweep denoising
- [`params_sc_empty_droplets()`](https://bixverse.github.io/bixverse/reference/params_sc_empty_droplets.md)
  : Parameters for identifying empty droplets
- [`infer_empty_droplets()`](https://bixverse.github.io/bixverse/reference/infer_empty_droplets.md)
  : Call empty droplets from the library sizes
- [`params_norm_doublets_defaults()`](https://bixverse.github.io/bixverse/reference/params_norm_doublets_defaults.md)
  : Helper function to generate normalisation defaults for doublet
  detection.
- [`params_boost()`](https://bixverse.github.io/bixverse/reference/params_boost.md)
  : Wrapper function for Boost parameters
- [`params_sc_hvg()`](https://bixverse.github.io/bixverse/reference/params_sc_hvg.md)
  : Wrapper function for HVG detection parameters.
- [`params_sc_pca()`](https://bixverse.github.io/bixverse/reference/params_sc_pca.md)
  : Wrapper for PCA specifically designed for single cells
- [`params_sc_sctransform()`](https://bixverse.github.io/bixverse/reference/params_sc_sctransform.md)
  : Wrapper function for scTransform (v2) parameters
- [`params_sc_apr()`](https://bixverse.github.io/bixverse/reference/params_sc_apr.md)
  : Wrapper function for analytic Pearson residual parameters
- [`params_scrublet()`](https://bixverse.github.io/bixverse/reference/params_scrublet.md)
  : Wrapper function for Scrublet doublet detection parameters
- [`params_sc_fast_cluster()`](https://bixverse.github.io/bixverse/reference/params_sc_fast_cluster.md)
  : Fast single cell clustering parameters
- [`params_sc_neighbours()`](https://bixverse.github.io/bixverse/reference/params_sc_neighbours.md)
  : Wrapper function for parameters for neighbour identification in
  single cell
- [`params_scdblfinder()`](https://bixverse.github.io/bixverse/reference/params_scdblfinder.md)
  : Wrapper function for scDblFinder doublet detection parameters
- [`params_hvg_defaults()`](https://bixverse.github.io/bixverse/reference/params_hvg_defaults.md)
  : Helper function to generate HVG defaults
- [`params_hvg_scran_defaults()`](https://bixverse.github.io/bixverse/reference/params_hvg_scran_defaults.md)
  : Helper function to generate the scran HVG trend defaults
- [`params_pca_defaults()`](https://bixverse.github.io/bixverse/reference/params_pca_defaults.md)
  : Helper function to generate default parameters for PCA
- [`params_knn_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_defaults.md)
  : Helper function to generate kNN defaults
- [`params_knn_graph_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_graph_defaults.md)
  : Helper function to generate the kNN graph defaults
- [`params_sc_knn()`](https://bixverse.github.io/bixverse/reference/params_sc_knn.md)
  : Parameters for single cell kNN searches
- [`params_kmeans_defaults()`](https://bixverse.github.io/bixverse/reference/params_kmeans_defaults.md)
  : K-mean parameter defaults.
- [`params_fast_cluster_default()`](https://bixverse.github.io/bixverse/reference/params_fast_cluster_default.md)
  : Helper function to generate default parameters for the fast
  clustering for the doublet detection methods

## Single cell batch correction methods

Batch correction methods and metrics for single cell

- [`fast_mnn_sc()`](https://bixverse.github.io/bixverse/reference/fast_mnn_sc.md)
  : Run fastMNN
- [`harmony_sc()`](https://bixverse.github.io/bixverse/reference/harmony_sc.md)
  : Run Harmony
- [`harmony_v1_sc()`](https://bixverse.github.io/bixverse/reference/harmony_v1_sc.md)
  : Run Harmony v1
- [`bbknn_sc()`](https://bixverse.github.io/bixverse/reference/bbknn_sc.md)
  : Run BBKNN
- [`seurat_cca_sc()`](https://bixverse.github.io/bixverse/reference/seurat_cca_sc.md)
  : Run Seurat CCA integration
- [`seurat_rpca_sc()`](https://bixverse.github.io/bixverse/reference/seurat_rpca_sc.md)
  : Run Seurat rPCA integration
- [`calculate_kbet_sc()`](https://bixverse.github.io/bixverse/reference/calculate_kbet_sc.md)
  : Calculate kBET scores
- [`calculate_batch_asw_sc()`](https://bixverse.github.io/bixverse/reference/calculate_batch_asw_sc.md)
  : Calculate batch average silhouette width
- [`calculate_lisi_sc()`](https://bixverse.github.io/bixverse/reference/calculate_lisi_sc.md)
  : Calculate LISI scores (iLISI or cLISI)
- [`calculate_pcr_sc()`](https://bixverse.github.io/bixverse/reference/calculate_pcr_sc.md)
  : Calculate the principal component regression on batch
- [`calculate_cell_type_asw_sc()`](https://bixverse.github.io/bixverse/reference/calculate_cell_type_asw_sc.md)
  : Calculate cell type average silhouette width
- [`calculate_graph_connectivity_sc()`](https://bixverse.github.io/bixverse/reference/calculate_graph_connectivity_sc.md)
  : Calculate the graph connectivity per cell type
- [`calculate_integration_metrics_sc()`](https://bixverse.github.io/bixverse/reference/calculate_integration_metrics_sc.md)
  : Calculate a summary of integration metrics
- [`params_sc_fastmnn()`](https://bixverse.github.io/bixverse/reference/params_sc_fastmnn.md)
  : Wrapper function for the fastMNN parameters
- [`params_sc_harmony()`](https://bixverse.github.io/bixverse/reference/params_sc_harmony.md)
  : Default parameters for Harmony batch correction
- [`params_sc_harmony_v2()`](https://bixverse.github.io/bixverse/reference/params_sc_harmony_v2.md)
  : Default parameters for Harmony v2 batch correction
- [`params_sc_bbknn()`](https://bixverse.github.io/bixverse/reference/params_sc_bbknn.md)
  : Wrapper function for the BBKNN parameters
- [`params_sc_seurat_cca()`](https://bixverse.github.io/bixverse/reference/params_sc_seurat_cca.md)
  : Wrapper function for the Seurat CCA parameters
- [`params_sc_seurat_rpca()`](https://bixverse.github.io/bixverse/reference/params_sc_seurat_rpca.md)
  : Wrapper function for the Seurat rPCA parameters

## Single cell analysis methods

A large number of different methods to extract insights from your single
cell experiment. Gene set scoring, DGEs, kNN generations, pseudo-bulk
count extraction, miloR, Hotspot, VISION and SCENIC.

- [`aucell_sc()`](https://bixverse.github.io/bixverse/reference/aucell_sc.md)
  : Calculate AUC scores (akin to AUCell)

- [`ucell_sc()`](https://bixverse.github.io/bixverse/reference/ucell_sc.md)
  : Calculate UCell scores

- [`smooth_scores_sc()`](https://bixverse.github.io/bixverse/reference/smooth_scores_sc.md)
  : Smooth per-cell scores over the kNN graph

- [`module_scores_sc()`](https://bixverse.github.io/bixverse/reference/module_scores_sc.md)
  : Calculate module activity scores

- [`fast_cluster_sc()`](https://bixverse.github.io/bixverse/reference/fast_cluster_sc.md)
  : Run fast clustering on a SingleCells object

- [`find_clusters_sc()`](https://bixverse.github.io/bixverse/reference/find_clusters_sc.md)
  : Graph-based clustering of cells on the neighbour graph

- [`find_markers_sc()`](https://bixverse.github.io/bixverse/reference/find_markers_sc.md)
  : Calculate DGE between two cell groups

- [`find_all_markers_sc()`](https://bixverse.github.io/bixverse/reference/find_all_markers_sc.md)
  : Find all markers

- [`find_specific_markers_sc()`](https://bixverse.github.io/bixverse/reference/find_specific_markers_sc.md)
  : Find markers that are specific to a cell group

- [`get_pseudobulked_sc()`](https://bixverse.github.io/bixverse/reference/get_pseudobulked_sc.md)
  : Generate pseudo-bulked matrices

- [`generate_knn_sc()`](https://bixverse.github.io/bixverse/reference/generate_knn_sc.md)
  :

  Generate a `SingleCellNearestNeighbour` from a single cell class

- [`get_differential_abundance_res()`](https://bixverse.github.io/bixverse/reference/get_differential_abundance_res.md)
  : Get the differential abundance results

- [`hotspot_autocor_sc()`](https://bixverse.github.io/bixverse/reference/hotspot_autocor_sc.md)
  : Calculate the local auto-correlation of a gene

- [`hotspot_gene_cor_sc()`](https://bixverse.github.io/bixverse/reference/hotspot_gene_cor_sc.md)
  : Calculate the local pairwise gene-gene correlation

- [`generate_hotspot_membership()`](https://bixverse.github.io/bixverse/reference/generate_hotspot_membership.md)
  : Identify hotspot gene clusters

- [`get_hotspot_membership()`](https://bixverse.github.io/bixverse/reference/get_hotspot_membership.md)
  : Get the hotspot gene membership table

- [`get_miloR_abundances_sc()`](https://bixverse.github.io/bixverse/reference/get_miloR_abundances_sc.md)
  : Generate an miloR abundance object for differential abundance
  testing

- [`meld_sc()`](https://bixverse.github.io/bixverse/reference/meld_sc.md)
  : Run MELD signal smoothing for differential abundance estimation

- [`nebula_sc()`](https://bixverse.github.io/bixverse/reference/nebula_sc.md)
  : Run NEBULA on single cells

- [`run_palantir_sc()`](https://bixverse.github.io/bixverse/reference/run_palantir_sc.md)
  : Run Palantir trajectory inference

- [`run_paga_sc()`](https://bixverse.github.io/bixverse/reference/run_paga_sc.md)
  : Run PAGA graph abstraction

- [`run_gene_trends_sc()`](https://bixverse.github.io/bixverse/reference/run_gene_trends_sc.md)
  : Fit gene trends over Palantir pseudotime

- [`run_scslide_sc()`](https://bixverse.github.io/bixverse/reference/run_scslide_sc.md)
  : Landmark densities per sample with scSLIDE

- [`scslide_landmark_counts_sc()`](https://bixverse.github.io/bixverse/reference/scslide_landmark_counts_sc.md)
  : Landmark densities per sample from two embeddings you already have

- [`sample_diffusion_map()`](https://bixverse.github.io/bixverse/reference/sample_diffusion_map.md)
  : Sample coordinates from landmark densities

- [`infer_cnv_sc()`](https://bixverse.github.io/bixverse/reference/infer_cnv_sc.md)
  : Infer copy numbers from expression

- [`bonsai_sc()`](https://bixverse.github.io/bixverse/reference/bonsai_sc.md)
  : Build a Bonsai tree over the cells

- [`relayout_bonsai()`](https://bixverse.github.io/bixverse/reference/relayout_bonsai.md)
  : Recompute the layout of a Bonsai tree

- [`set_bonsai_embedding()`](https://bixverse.github.io/bixverse/reference/set_bonsai_embedding.md)
  : Store the leaf coordinates of a Bonsai tree as an embedding

- [`get_index_cells()`](https://bixverse.github.io/bixverse/reference/get_index_cells.md)
  : Get the index cells

- [`add_nhoods_info()`](https://bixverse.github.io/bixverse/reference/add_nhoods_info.md)
  : Add neighbourhood info on majority cell type

- [`filter_nhoods()`](https://bixverse.github.io/bixverse/reference/filter_nhoods.md)
  : Find a redundancy-free subset of the neighbourhoods

- [`group_nhoods()`](https://bixverse.github.io/bixverse/reference/group_nhoods.md)
  : Group differentially abundant neighbourhoods

- [`find_nhood_group_markers_sc()`](https://bixverse.github.io/bixverse/reference/find_nhood_group_markers_sc.md)
  : Find the markers of a neighbourhood group

- [`test_nhood_group_dge_sc()`](https://bixverse.github.io/bixverse/reference/test_nhood_group_dge_sc.md)
  : Test differential expression within a neighbourhood group

- [`de_nhoods_sc()`](https://bixverse.github.io/bixverse/reference/de_nhoods_sc.md)
  : Run MiloDE differential expression within each neighbourhood

- [`test_proportions_sc()`](https://bixverse.github.io/bixverse/reference/test_proportions_sc.md)
  : Test cell population proportions between samples

- [`test_nhoods()`](https://bixverse.github.io/bixverse/reference/test_nhoods.md)
  : Test neighbourhoods for differential abundance

- [`vision_sc()`](https://bixverse.github.io/bixverse/reference/vision_sc.md)
  : Calculate VISION scores

- [`vision_w_autocor_sc()`](https://bixverse.github.io/bixverse/reference/vision_w_autocor_sc.md)
  : Calculate VISION scores (with auto-correlation scores)

- [`lm_activity_sc()`](https://bixverse.github.io/bixverse/reference/lm_activity_sc.md)
  : Calculate ULM / MLM activity scores per cell

- [`identify_tf_to_genes()`](https://bixverse.github.io/bixverse/reference/identify_tf_to_genes.md)
  : Identify the TF to gene regulation

- [`scenic_gene_filter_sc()`](https://bixverse.github.io/bixverse/reference/scenic_gene_filter_sc.md)
  : Filter genes for SCENIC GRN inference

- [`scenic_grn_sc()`](https://bixverse.github.io/bixverse/reference/scenic_grn_sc.md)
  : Run SCENIC GRN inference

- [`get_cistarget_res()`](https://bixverse.github.io/bixverse/reference/get_cistarget_res.md)
  : Extract the TF to gene data from the ScenicGrn object

- [`get_tf_to_gene()`](https://bixverse.github.io/bixverse/reference/get_tf_to_gene.md)
  : Extract the TF to gene data from the ScenicGrn object

- [`tf_to_genes_correlations()`](https://bixverse.github.io/bixverse/reference/tf_to_genes_correlations.md)
  : Generate TF to gene correlations

- [`tf_to_genes_motif_enrichment()`](https://bixverse.github.io/bixverse/reference/tf_to_genes_motif_enrichment.md)
  : Run the SCENIC motif enrichment

- [`binarise_regulon_activity()`](https://bixverse.github.io/bixverse/reference/binarise_regulon_activity.md)
  : Binarise regulon activity into on/off calls

- [`build_regulons()`](https://bixverse.github.io/bixverse/reference/build_regulons.md)
  : Build the final regulons

- [`extract_binary_heatmap_data()`](https://bixverse.github.io/bixverse/reference/extract_binary_heatmap_data.md)
  : Extract plot-ready data for a binary heatmap

- [`nmf_sc()`](https://bixverse.github.io/bixverse/reference/nmf_sc.md)
  : Run single-run NMF on single cell or meta cell data

- [`stabilised_nmf_sc()`](https://bixverse.github.io/bixverse/reference/stabilised_nmf_sc.md)
  : Run stabilised (multi-run) NMF on single cell or meta cell data

- [`consensus_nmf_sc()`](https://bixverse.github.io/bixverse/reference/consensus_nmf_sc.md)
  : Run consensus NMF on single cell or meta cell data

- [`nmf_k_sweep_sc()`](https://bixverse.github.io/bixverse/reference/nmf_k_sweep_sc.md)
  : Sweep k for consensus NMF on single cell or meta cell data

- [`run_lda()`](https://bixverse.github.io/bixverse/reference/run_lda.md)
  : Fit a latent Dirichlet allocation model

- [`lda_k_sweep()`](https://bixverse.github.io/bixverse/reference/lda_k_sweep.md)
  : Sweep the topic count for LDA

- [`dialogue_sc()`](https://bixverse.github.io/bixverse/reference/dialogue_sc.md)
  : Find multicellular programmes with DIALOGUE

- [`get_best_run()`](https://bixverse.github.io/bixverse/reference/get_best_run.md)
  : Get the best run from a stabilised NMF result

- [`get_best_model()`](https://bixverse.github.io/bixverse/reference/get_best_model.md)
  : Get the selected model from an LDA topic count sweep

- [`get_stability()`](https://bixverse.github.io/bixverse/reference/get_stability.md)
  : Get the consensus NMF stability diagnostics

- [`get_top_terms()`](https://bixverse.github.io/bixverse/reference/get_top_terms.md)
  : Get the highest-probability terms per topic

- [`get_w()`](https://bixverse.github.io/bixverse/reference/get_w.md) :
  Get the W (gene loadings) matrix

- [`get_h()`](https://bixverse.github.io/bixverse/reference/get_h.md) :
  Get the H (cell activations) matrix

- [`plot(`*`<NmfKSweepResult>`*`)`](https://bixverse.github.io/bixverse/reference/plot.NmfKSweepResult.md)
  : Plot a consensus NMF k sweep

- [`plot(`*`<LdaKSweepResult>`*`)`](https://bixverse.github.io/bixverse/reference/plot.LdaKSweepResult.md)
  : Plot the LDA topic count sweep

- [`params_sc_aucell()`](https://bixverse.github.io/bixverse/reference/params_sc_aucell.md)
  : Wrapper function for parameters for AUCell

- [`params_sc_ucell()`](https://bixverse.github.io/bixverse/reference/params_sc_ucell.md)
  : Wrapper function for parameters for UCell

- [`params_sc_hotspot()`](https://bixverse.github.io/bixverse/reference/params_sc_hotspot.md)
  : Wrapper function for parameters for HotSpot

- [`params_sc_miloR()`](https://bixverse.github.io/bixverse/reference/params_sc_miloR.md)
  : Wrapper function for parameters for MiloR

- [`params_nebula()`](https://bixverse.github.io/bixverse/reference/params_nebula.md)
  : Wrapper function for parameters for NEBULA

- [`params_sc_vision()`](https://bixverse.github.io/bixverse/reference/params_sc_vision.md)
  : Wrapper function for parameters for VISION with auto-correlation

- [`params_scenic()`](https://bixverse.github.io/bixverse/reference/params_scenic.md)
  : Constructor for SCENIC parameters

- [`params_scenic_extra_trees_defaults()`](https://bixverse.github.io/bixverse/reference/params_scenic_extra_trees_defaults.md)
  : Default parameters for the SCENIC ExtraTrees regression learner

- [`params_scenic_gradient_boosting_defaults()`](https://bixverse.github.io/bixverse/reference/params_scenic_gradient_boosting_defaults.md)
  : Default parameters for the SCENIC GradientBoosting (GRNBoost2)
  regression learner

- [`params_scenic_random_forest_defaults()`](https://bixverse.github.io/bixverse/reference/params_scenic_random_forest_defaults.md)
  : Default parameters for the SCENIC RandomForest regression learner

- [`params_scenic_binarise()`](https://bixverse.github.io/bixverse/reference/params_scenic_binarise.md)
  : Wrapper function for parameters for the SCENIC binarisation

- [`params_binary_heatmap()`](https://bixverse.github.io/bixverse/reference/params_binary_heatmap.md)
  : Wrapper function for parameters for binary heatmap data

- [`params_meld()`](https://bixverse.github.io/bixverse/reference/params_meld.md)
  : Constructor for MELD parameters

- [`params_sc_palantir()`](https://bixverse.github.io/bixverse/reference/params_sc_palantir.md)
  : Wrapper function for Palantir parameters

- [`params_sc_branch_selection()`](https://bixverse.github.io/bixverse/reference/params_sc_branch_selection.md)
  : Wrapper function for the branch cell selection parameters

- [`params_sc_gene_trends()`](https://bixverse.github.io/bixverse/reference/params_sc_gene_trends.md)
  : Wrapper function for gene trend parameters

- [`params_scslide()`](https://bixverse.github.io/bixverse/reference/params_scslide.md)
  : Wrapper function for the scSLIDE parameters

- [`params_sample_dm()`](https://bixverse.github.io/bixverse/reference/params_sample_dm.md)
  : Wrapper function for the sample diffusion map parameters

- [`params_sc_cnv()`](https://bixverse.github.io/bixverse/reference/params_sc_cnv.md)
  : Wrapper function for the copy number inference parameters

- [`params_sc_bonsai()`](https://bixverse.github.io/bixverse/reference/params_sc_bonsai.md)
  : Wrapper function for Bonsai parameters

- [`params_nmf_hals()`](https://bixverse.github.io/bixverse/reference/params_nmf_hals.md)
  : Wrapper function for NMF (HALS) parameters

- [`params_nmf_consensus()`](https://bixverse.github.io/bixverse/reference/params_nmf_consensus.md)
  : Wrapper function for consensus NMF parameters

- [`params_lda()`](https://bixverse.github.io/bixverse/reference/params_lda.md)
  : Wrapper function for the LDA parameters

- [`params_dialogue_pmd()`](https://bixverse.github.io/bixverse/reference/params_dialogue_pmd.md)
  : Wrapper function for the DIALOGUE decomposition parameters

- [`params_dialogue_hlm()`](https://bixverse.github.io/bixverse/reference/params_dialogue_hlm.md)
  : Wrapper function for the DIALOGUE mixed model parameters

- [`params_dialogue_refine()`](https://bixverse.github.io/bixverse/reference/params_dialogue_refine.md)
  : Wrapper function for the DIALOGUE refinement parameters

## Single cell ATAC

ATAC-only experiments and ATAC next to the RNA. Loading from fragment
files or 10x peak matrices, fragment QC, multiplets, peak calling,
TF-IDF and LSI, integration, gene activity and peak to gene links.

- [`SingleCellsAtac()`](https://bixverse.github.io/bixverse/reference/SingleCellsAtac.md)
  : bixverse single cell ATAC class
- [`load_atac_fragments()`](https://bixverse.github.io/bixverse/reference/load_atac_fragments.md)
  : Load an ATAC-only experiment from a fragment file
- [`load_atac_tenx()`](https://bixverse.github.io/bixverse/reference/load_atac_tenx.md)
  : Load an ATAC-only experiment from a 10x peak matrix h5
- [`add_atac_tenx_sc()`](https://bixverse.github.io/bixverse/reference/add_atac_tenx_sc.md)
  : Add the peaks of a 10x multiome h5 as the ATAC store
- [`add_atac_fragments_sc()`](https://bixverse.github.io/bixverse/reference/add_atac_fragments_sc.md)
  : Count a fragment file into peaks or genome tiles as the ATAC store
- [`barcode_fragment_counts()`](https://bixverse.github.io/bixverse/reference/barcode_fragment_counts.md)
  : Fragments per barcode, every barcode in the file
- [`read_cellranger_barcodes()`](https://bixverse.github.io/bixverse/reference/read_cellranger_barcodes.md)
  : Read the cell barcodes Cell Ranger ATAC called
- [`merge_fragments()`](https://bixverse.github.io/bixverse/reference/merge_fragments.md)
  : Merge per-sample fragment files into one
- [`fragment_qc_sc()`](https://bixverse.github.io/bixverse/reference/fragment_qc_sc.md)
  : Per-cell QC from the fragment file
- [`fragment_profiles_sc()`](https://bixverse.github.io/bixverse/reference/fragment_profiles_sc.md)
  : TSS insertion profile and fragment length histogram of the kept
  cells
- [`amulet_sc()`](https://bixverse.github.io/bixverse/reference/amulet_sc.md)
  : Flag multiplets from fragment overlaps (AMULET)
- [`params_atac_amulet()`](https://bixverse.github.io/bixverse/reference/params_atac_amulet.md)
  : Wrapper function for the AMULET parameters
- [`call_peaks_sc()`](https://bixverse.github.io/bixverse/reference/call_peaks_sc.md)
  : Call peaks on the kept cells, pooled or per group
- [`params_atac_call_peaks()`](https://bixverse.github.io/bixverse/reference/params_atac_call_peaks.md)
  : Wrapper function for the ATAC peak calling parameters
- [`remove_blacklisted()`](https://bixverse.github.io/bixverse/reference/remove_blacklisted.md)
  : Drop the peaks that overlap a blacklist region
- [`annotate_peaks_sc()`](https://bixverse.github.io/bixverse/reference/annotate_peaks_sc.md)
  : The closest gene of every ATAC feature
- [`run_tfidf_sc()`](https://bixverse.github.io/bixverse/reference/run_tfidf_sc.md)
  : Switch the ATAC store to TF-IDF over the kept cells
- [`find_top_features_sc()`](https://bixverse.github.io/bixverse/reference/find_top_features_sc.md)
  : Find the most accessible features
- [`calculate_lsi_sc()`](https://bixverse.github.io/bixverse/reference/calculate_lsi_sc.md)
  : LSI over the TF-IDF of the kept cells
- [`params_atac_lsi()`](https://bixverse.github.io/bixverse/reference/params_atac_lsi.md)
  : Wrapper function for the ATAC LSI parameters
- [`get_lsi_depth_cor()`](https://bixverse.github.io/bixverse/reference/get_lsi_depth_cor.md)
  : Correlation of each LSI component with the library size
- [`project_lsi_sc()`](https://bixverse.github.io/bixverse/reference/project_lsi_sc.md)
  : Project the query's kept cells onto the reference LSI
- [`run_rlsi_sc()`](https://bixverse.github.io/bixverse/reference/run_rlsi_sc.md)
  : rLSI integration
- [`params_atac_rlsi()`](https://bixverse.github.io/bixverse/reference/params_atac_rlsi.md)
  : Wrapper function for the rLSI integration parameters
- [`gene_activity_sc()`](https://bixverse.github.io/bixverse/reference/gene_activity_sc.md)
  : Count fragments over gene body plus promoter into a gene activity
  store
- [`get_gene_activity()`](https://bixverse.github.io/bixverse/reference/get_gene_activity.md)
  : Open an experiment's gene activity store
- [`params_atac_gene_activity()`](https://bixverse.github.io/bixverse/reference/params_atac_gene_activity.md)
  : Wrapper function for the gene activity parameters
- [`peak_to_gene_sc()`](https://bixverse.github.io/bixverse/reference/peak_to_gene_sc.md)
  : Link peaks to nearby genes by correlation over groups of cells

## Single cell multi-modal analysis methods

Methods to analyse multi-modal single cell data

- [`calculate_pca_adt_sc()`](https://bixverse.github.io/bixverse/reference/calculate_pca_adt_sc.md)
  : Calculate the PCA on top of the normalised ADT counts
- [`generate_wnn_graph_sc()`](https://bixverse.github.io/bixverse/reference/generate_wnn_graph_sc.md)
  : Generate a weighted nearest neighbour (WNN) graph
- [`params_sc_wnn()`](https://bixverse.github.io/bixverse/reference/params_sc_wnn.md)
  : Wrapper function for WNN parameters

## Single-cell related classes and methods

Additional helpers for specific small sub classes used in single cell.

- [`calc_knn_metrics()`](https://bixverse.github.io/bixverse/reference/calc_knn_metrics.md)
  : Calculate recall at k and distance ratio
- [`get_centroids_sc()`](https://bixverse.github.io/bixverse/reference/get_centroids_sc.md)
  : Get k-means centroids from a fast cluster result
- [`get_feature_mat()`](https://bixverse.github.io/bixverse/reference/get_feature_mat.md)
  : Get the feature matrix used for the classifier
- [`get_kmeans_clusters()`](https://bixverse.github.io/bixverse/reference/get_kmeans_clusters.md)
  : Get k-means cluster assignments from a fast cluster result
- [`get_knn_dist()`](https://bixverse.github.io/bixverse/reference/get_knn_dist.md)
  : Get the KNN distance
- [`get_marker_summary()`](https://bixverse.github.io/bixverse/reference/get_marker_summary.md)
  : Get the per-gene marker summaries across all rivals
- [`get_marker_comparisons()`](https://bixverse.github.io/bixverse/reference/get_marker_comparisons.md)
  : Get the per-rival marker statistics
- [`get_data()`](https://bixverse.github.io/bixverse/reference/get_data.md)
  : Get the ready obs data from various sub method
- [`get_scores()`](https://bixverse.github.io/bixverse/reference/get_scores.md)
  : Get scores
- [`new_sc_knn()`](https://bixverse.github.io/bixverse/reference/new_sc_knn.md)
  : Helper function to generate kNN data with distances

## Reference mapping and cell type annotations in single cell

Helpers to do reference mapping and cell type identification in single
cell

- [`SymphonyReference()`](https://bixverse.github.io/bixverse/reference/SymphonyReference.md)
  : bixverse SymphonyReference class
- [`add_symphony_labels()`](https://bixverse.github.io/bixverse/reference/add_symphony_labels.md)
  : Add labels to a Symphony reference post-hoc
- [`build_symphony_ref()`](https://bixverse.github.io/bixverse/reference/build_symphony_ref.md)
  : Build a Symphony reference from a SingleCells object
- [`transfer_labels_symphony()`](https://bixverse.github.io/bixverse/reference/transfer_labels_symphony.md)
  : Transfer labels from a Symphony reference to a query via kNN
  majority vote
- [`transfer_labels_seurat_sc()`](https://bixverse.github.io/bixverse/reference/transfer_labels_seurat_sc.md)
  : Seurat label transfer
- [`params_sc_seurat_transfer()`](https://bixverse.github.io/bixverse/reference/params_sc_seurat_transfer.md)
  : Wrapper function for the Seurat label transfer parameters
- [`get_symphony_hvg_names()`](https://bixverse.github.io/bixverse/reference/get_symphony_hvg_names.md)
  : Getter for the HVG gene names of a Symphony reference
- [`get_symphony_labels()`](https://bixverse.github.io/bixverse/reference/get_symphony_labels.md)
  : Getter for the stored labels of a Symphony reference
- [`get_symphony_loadings()`](https://bixverse.github.io/bixverse/reference/get_symphony_loadings.md)
  : Getter for the PCA loadings of a Symphony reference
- [`get_symphony_z_corr()`](https://bixverse.github.io/bixverse/reference/get_symphony_z_corr.md)
  : Getter for the corrected embedding of a Symphony reference
- [`map_symphony_query()`](https://bixverse.github.io/bixverse/reference/map_symphony_query.md)
  : Map a SingleCells query onto a Symphony reference
- [`prepare_cell_markers()`](https://bixverse.github.io/bixverse/reference/prepare_cell_markers.md)
  : Helper function to prepare cell markers
- [`calc_sc_type_scores()`](https://bixverse.github.io/bixverse/reference/calc_sc_type_scores.md)
  : Calculate ScType scores per cell
- [`score_clusters()`](https://bixverse.github.io/bixverse/reference/score_clusters.md)
  : Score clusters based on ScType
- [`assign_sc_type()`](https://bixverse.github.io/bixverse/reference/assign_sc_type.md)
  : Assign cell types per cell based on ScType
- [`params_sctype_cells()`](https://bixverse.github.io/bixverse/reference/params_sctype_cells.md)
  : Parameters for the per-cell ScType assignment
- [`params_symphony_map()`](https://bixverse.github.io/bixverse/reference/params_symphony_map.md)
  : Default parameters for Symphony query mapping

## Single cell ligand receptor

Classes, functions and generics/methods for ligand receptor analysis for
single cell.

- [`as_ligand_target_influence()`](https://bixverse.github.io/bixverse/reference/as_ligand_target_influence.md)
  :

  Wrap an existing ligand-target matrix as a `LigandTargetInfluence`

- [`cellphonedb_sc()`](https://bixverse.github.io/bixverse/reference/cellphonedb_sc.md)
  : CellPhoneDB ligand-receptor analysis

- [`compute_expression_info_sc()`](https://bixverse.github.io/bixverse/reference/compute_expression_info_sc.md)
  : Compute per-cluster mean expression and expressing fraction for a
  gene set

- [`generate_ligand_target_influence()`](https://bixverse.github.io/bixverse/reference/generate_ligand_target_influence.md)
  : Generate the ligand to target influence matrix

- [`get_cellphonedb_db()`](https://bixverse.github.io/bixverse/reference/get_cellphonedb_db.md)
  : Download the CellPhoneDB ligand-receptor database

- [`get_influence()`](https://bixverse.github.io/bixverse/reference/get_influence.md)
  : Get the ligand-target influence matrix

- [`ligand_activity_scores()`](https://bixverse.github.io/bixverse/reference/ligand_activity_scores.md)
  : Compute ligand activity scores against gene sets

- [`params_ligand_target()`](https://bixverse.github.io/bixverse/reference/params_ligand_target.md)
  : Parameters for ligand to target influence computation

- [`params_sc_cellphonedb()`](https://bixverse.github.io/bixverse/reference/params_sc_cellphonedb.md)
  : Parameters for the CellPhoneDB analysis

- [`prioritise_interactions()`](https://bixverse.github.io/bixverse/reference/prioritise_interactions.md)
  : Prioritise sender-ligand-receiver-receptor interactions

## Single cell plotting stuff

Various helpers that generate data for plotting single cell, such as 2D
embeddings, or extract specific columns from the metadata or genes (and
their summaries) from the binary storage files.

- [`sc_knn_to_nearest_neighbours()`](https://bixverse.github.io/bixverse/reference/sc_knn_to_nearest_neighbours.md)
  : Convert SingleCellNearestNeighbour to manifoldsR NearestNeighbours
- [`umap_sc()`](https://bixverse.github.io/bixverse/reference/umap_sc.md)
  : Run UMAP on a SingleCells/MetaCells object
- [`densmap_sc()`](https://bixverse.github.io/bixverse/reference/densmap_sc.md)
  : Run densMAP on a SingleCells/MetaCells object
- [`tsne_sc()`](https://bixverse.github.io/bixverse/reference/tsne_sc.md)
  : Run t-SNE on a SingleCells/MetaCells object
- [`densne_sc()`](https://bixverse.github.io/bixverse/reference/densne_sc.md)
  : Run den-SNE on a SingleCells/MetaCells object
- [`phate_sc()`](https://bixverse.github.io/bixverse/reference/phate_sc.md)
  : Run PHATE on a SingleCells/MetaCells object
- [`forceatlas2_sc()`](https://bixverse.github.io/bixverse/reference/forceatlas2_sc.md)
  : Run ForceAtlas2 on a SingleCells/MetaCells object
- [`extract_dot_plot_data()`](https://bixverse.github.io/bixverse/reference/extract_dot_plot_data.md)
  : Extract grouped gene statistics for dot plots
- [`extract_gene_expression()`](https://bixverse.github.io/bixverse/reference/extract_gene_expression.md)
  : Extract normalised gene expression for plotting
- [`extract_embedding_data()`](https://bixverse.github.io/bixverse/reference/extract_embedding_data.md)
  : Extract embedding coordinates for plotting
- [`extract_feature_pair()`](https://bixverse.github.io/bixverse/reference/extract_feature_pair.md)
  : Extract a pair of features for scatter / hex plots
- [`extract_feature_plot_data()`](https://bixverse.github.io/bixverse/reference/extract_feature_plot_data.md)
  : Extract per-cell expression mapped onto an embedding
- [`extract_gene_violin_data()`](https://bixverse.github.io/bixverse/reference/extract_gene_violin_data.md)
  : Extract per-cell expression grouped for violin plots
- [`extract_paga_plot_data()`](https://bixverse.github.io/bixverse/reference/extract_paga_plot_data.md)
  : Extract the PAGA graph positioned on an embedding
- [`extract_milo_plot_data()`](https://bixverse.github.io/bixverse/reference/extract_milo_plot_data.md)
  : Extract the miloR neighbourhood graph positioned on an embedding

## Statistical functions

Any types of functions that help with statistics

- [`calculate_effect_size()`](https://bixverse.github.io/bixverse/reference/calculate_effect_size.md)
  : Calculate the Hedge's G effect between two matrices
- [`calculate_tom()`](https://bixverse.github.io/bixverse/reference/calculate_tom.md)
  : Calculate the TOM from a correlation matrix
- [`calculate_tom_from_exp()`](https://bixverse.github.io/bixverse/reference/calculate_tom_from_exp.md)
  : Calculate the TOM from an expression matrix
- [`f1_score_confusion_mat()`](https://bixverse.github.io/bixverse/reference/f1_score_confusion_mat.md)
  : F1 scores on top of a confusion matrix
- [`fast_ica_rust()`](https://bixverse.github.io/bixverse/reference/fast_ica_rust.md)
  : Fast ICA via Rust
- [`fast_ica_rust_helper()`](https://bixverse.github.io/bixverse/reference/fast_ica_rust_helper.md)
  : Fast ICA via Rust from processed data
- [`get_inflection_point()`](https://bixverse.github.io/bixverse/reference/get_inflection_point.md)
  : Identify the inflection point for elbow-like data
- [`ot_harmonic_score()`](https://bixverse.github.io/bixverse/reference/ot_harmonic_score.md)
  : Calculates a harmonic sum normalised between 0 to 1.
- [`robust_scale()`](https://bixverse.github.io/bixverse/reference/robust_scale.md)
  : Robust scaler.
- [`run_ppca()`](https://bixverse.github.io/bixverse/reference/run_ppca.md)
  **\[experimental\]** : Probabilistic PCA on a matrix with missing
  values
- [`run_bpca()`](https://bixverse.github.io/bixverse/reference/run_bpca.md)
  **\[experimental\]** : Bayesian PCA on a matrix with missing values
- [`params_ppca()`](https://bixverse.github.io/bixverse/reference/params_ppca.md)
  : Wrapper function for probabilistic PCA parameters
- [`params_bpca()`](https://bixverse.github.io/bixverse/reference/params_bpca.md)
  : Wrapper function for Bayesian PCA parameters

## Plotting helpers

Some core plotting helpers in the package (usually for QC). The ones to
plot downstream results can be found in bixverse.plots.

- [`plot_boxplot_normalization()`](https://bixverse.github.io/bixverse/reference/plot_boxplot_normalization.md)
  : Helper plot function for boxplot of normalised data
- [`plot_epsilon_res()`](https://bixverse.github.io/bixverse/reference/plot_epsilon_res.md)
  : Plot the epsilon vs. power law goodness of fit result
- [`plot_hvgs()`](https://bixverse.github.io/bixverse/reference/plot_hvgs.md)
  : Plot the highly variable genes
- [`plot_ica_ncomp_params()`](https://bixverse.github.io/bixverse/reference/plot_ica_ncomp_params.md)
  : Plot various parameters with no comp
- [`plot_ica_stability_individual()`](https://bixverse.github.io/bixverse/reference/plot_ica_stability_individual.md)
  : Plot the stability of the ICA components
- [`plot_optimal_cuts()`](https://bixverse.github.io/bixverse/reference/plot_optimal_cuts.md)
  : Plot the k cuts vs median R2
- [`plot_pca()`](https://bixverse.github.io/bixverse/reference/plot_pca.md)
  : Helper plot function for pca with contrasts
- [`plot_pca_res()`](https://bixverse.github.io/bixverse/reference/plot_pca_res.md)
  : Plot the PCA data
- [`plot_preprocessing_genes()`](https://bixverse.github.io/bixverse/reference/plot_preprocessing_genes.md)
  : Helper plot function of distribution of genes by samples
- [`plot_preprocessing_outliers()`](https://bixverse.github.io/bixverse/reference/plot_preprocessing_outliers.md)
  : Helper plot function for identification of outliers
- [`plot_rbf_impact()`](https://bixverse.github.io/bixverse/reference/plot_rbf_impact.md)
  : Helper function to plot distance to affinity relationship
- [`plot_resolution_res()`](https://bixverse.github.io/bixverse/reference/plot_resolution_res.md)
  : Plot the resolution results.
- [`plot_voom_normalization()`](https://bixverse.github.io/bixverse/reference/plot_voom_normalization.md)
  : Helper plot function for Voom normalisation

## Data downloads and synthetic data generation

Functions and helpers to download or generate synthetic data.

- [`download_ahern_covid()`](https://bixverse.github.io/bixverse/reference/download_ahern_covid.md)
  : Download the COVID-19 PBMC data of the scSLIDE vignette

- [`download_cd34_data()`](https://bixverse.github.io/bixverse/reference/download_cd34_data.md)
  : Download the CD34 example data from SEACells

- [`download_dialogue_uc()`](https://bixverse.github.io/bixverse/reference/download_dialogue_uc.md)
  : Download the ulcerative colitis example data for DIALOGUE

- [`download_kang_pbmc()`](https://bixverse.github.io/bixverse/reference/download_kang_pbmc.md)
  : Download the Kang, et al. IFN-beta stimulated PBMC data

- [`download_thymus_ageing()`](https://bixverse.github.io/bixverse/reference/download_thymus_ageing.md)
  : Download the Baran-Gale, et al. ageing thymus data

- [`download_marrow_cd34()`](https://bixverse.github.io/bixverse/reference/download_marrow_cd34.md)
  : Download the marrow CD34 example data from Palantir

- [`download_pbmc3k()`](https://bixverse.github.io/bixverse/reference/download_pbmc3k.md)
  : Download PBMC3K data from Zenodo

- [`download_demuxlet_pbmc()`](https://bixverse.github.io/bixverse/reference/download_demuxlet_pbmc.md)
  : Download PBMCs with demuxlet doublet information

- [`download_pbmc_batches()`](https://bixverse.github.io/bixverse/reference/download_pbmc_batches.md)
  : Download two different PBMC data sets for batch correction testing

- [`download_pbmc_totalseq_data()`](https://bixverse.github.io/bixverse/reference/download_pbmc_totalseq_data.md)
  : Download the PBMC TotalSeq data with ADT counts

- [`download_pbmc_multiome()`](https://bixverse.github.io/bixverse/reference/download_pbmc_multiome.md)
  : Download the 10x PBMC unsorted 3k multiome data

- [`download_pbmc8k()`](https://bixverse.github.io/bixverse/reference/download_pbmc8k.md)
  : Download PBMC8K data from Zenodo

- [`download_pbmc_1k_5p()`](https://bixverse.github.io/bixverse/reference/download_pbmc_1k_5p.md)
  : Download the raw PBMC 1k 5' matrix from 10x Genomics

- [`calculate_sparsity_stats()`](https://bixverse.github.io/bixverse/reference/calculate_sparsity_stats.md)
  : Helper function to calculate the induced sparsity

- [`demo_single_cells()`](https://bixverse.github.io/bixverse/reference/demo_single_cells.md)
  :

  Ready-made `SingleCells` object for examples and tests

- [`generate_gene_module_data()`](https://bixverse.github.io/bixverse/reference/generate_gene_module_data.md)
  : Generates synthetic gene module data.

- [`generate_single_cell_test_data()`](https://bixverse.github.io/bixverse/reference/generate_single_cell_test_data.md)
  : Single cell test data

- [`generate_dialogue_test_data()`](https://bixverse.github.io/bixverse/reference/generate_dialogue_test_data.md)
  : Single cell test data with a planted multicellular programme

- [`generate_cellsweep_test_data()`](https://bixverse.github.io/bixverse/reference/generate_cellsweep_test_data.md)
  : Single cell test data with a planted ambient profile

- [`cell_cycle_genes`](https://bixverse.github.io/bixverse/reference/cell_cycle_genes.md)
  : Cell cycle genes

- [`write_cellranger_output()`](https://bixverse.github.io/bixverse/reference/write_cellranger_output.md)
  : Helper function to write data to a cell ranger like output

- [`write_h5ad_sc()`](https://bixverse.github.io/bixverse/reference/write_h5ad_sc.md)
  : Helper function to write data to h5ad format

- [`write_h5ad_sc_dense()`](https://bixverse.github.io/bixverse/reference/write_h5ad_sc_dense.md)
  : Helper function to write data to a dense h5ad file

- [`params_sc_synthetic_data()`](https://bixverse.github.io/bixverse/reference/params_sc_synthetic_data.md)
  : Default parameters for generation of synthetic single cell data
  (RNA)

- [`params_sc_synthetic_data_adt()`](https://bixverse.github.io/bixverse/reference/params_sc_synthetic_data_adt.md)
  : Default parameters for generation of synthetic single cell data
  (ADT)

- [`params_sc_synthetic_dialogue()`](https://bixverse.github.io/bixverse/reference/params_sc_synthetic_dialogue.md)
  : Default parameters for generation of synthetic DIALOGUE data

- [`params_sc_synthetic_cellsweep()`](https://bixverse.github.io/bixverse/reference/params_sc_synthetic_cellsweep.md)
  : Default parameters for generation of synthetic CellSweep data

- [`params_synthetic_bulk_rnaseq()`](https://bixverse.github.io/bixverse/reference/params_synthetic_bulk_rnaseq.md)
  : Wrapper function to generate synthetic bulk RNAseq parameters

- [`params_bulk_sparsity()`](https://bixverse.github.io/bixverse/reference/params_bulk_sparsity.md)
  : Wrapper function to generate bulk sparsification parameters

- [`synthetic_signal_matrix()`](https://bixverse.github.io/bixverse/reference/synthetic_signal_matrix.md)
  : Generates a simple synthetic, pseudo gene expression matrix

- [`simulate_dropouts()`](https://bixverse.github.io/bixverse/reference/simulate_dropouts.md)
  : Simulate sequencing-depth dropouts on synthetic bulk data

- [`synthetic_bulk_cor_matrix()`](https://bixverse.github.io/bixverse/reference/synthetic_bulk_cor_matrix.md)
  : Generates synthetic bulk RNAseq data

- [`synthetic_c_pca_data()`](https://bixverse.github.io/bixverse/reference/synthetic_c_pca_data.md)
  : Generates synthetic data for contrastive PCA exploration.

## Utils

All types of other random helpers without a clear pattern

- [`AnnDataParser`](https://bixverse.github.io/bixverse/reference/AnnDataParser.md)
  : Class for Anndata
- [`find_threshold_otsu()`](https://bixverse.github.io/bixverse/reference/find_threshold_otsu.md)
  : Find a threshold via the Otsu method
- [`install_agent_skill()`](https://bixverse.github.io/bixverse/reference/install_agent_skill.md)
  : Install the bixverse agent skill
- [`agent_skill_status()`](https://bixverse.github.io/bixverse/reference/agent_skill_status.md)
  : Installed bixverse agent skills and their versions
- [`skill_cli()`](https://bixverse.github.io/bixverse/reference/skill_cli.md)
  : Manage the agent skill from a shell
- [`knn_graph_label_propagation()`](https://bixverse.github.io/bixverse/reference/knn_graph_label_propagation.md)
  : kNN-based graph label propagation
- [`params_label_propagation()`](https://bixverse.github.io/bixverse/reference/params_label_propagation.md)
  : Wrapper function to generate label propagation parameters
- [`upper_triangle_to_sparse()`](https://bixverse.github.io/bixverse/reference/upper_triangle_to_sparse.md)
  : Transform an upper triangle-stored matrix to a sparse one
- [`upper_triangular_sym_mat`](https://bixverse.github.io/bixverse/reference/upper_triangular_sym_mat.md)
  : Class for symmetric correlation matrices
- [`to_snake_case()`](https://bixverse.github.io/bixverse/reference/to_snake_case.md)
  : Helper function to transform strings to snake_case

## Rust wrappers

Everything Rusty - only use this if you know what you are doing… Maybe
useful for your own package? Use with care and read the documentation!
The ones exposed here are general enough to be useful in other packages.
There is a lot more under the hood…

- [`rs_2d_loess()`](https://bixverse.github.io/bixverse/reference/rs_2d_loess.md)
  **\[experimental\]** : Rust implementation of a Loess function
- [`rs_adt_clr()`](https://bixverse.github.io/bixverse/reference/rs_adt_clr.md)
  **\[experimental\]** : Applies CLR normalisation on ADT counts
- [`rs_atac_amulet()`](https://bixverse.github.io/bixverse/reference/rs_atac_amulet.md)
  **\[experimental\]** : AMULET multiplet detection from fragment
  overlaps
- [`rs_atac_barcode_fragment_counts()`](https://bixverse.github.io/bixverse/reference/rs_atac_barcode_fragment_counts.md)
  **\[experimental\]** : Fragments per barcode
- [`rs_atac_call_peaks()`](https://bixverse.github.io/bixverse/reference/rs_atac_call_peaks.md)
  **\[experimental\]** : Call peaks per group of cells
- [`rs_atac_closest_genes()`](https://bixverse.github.io/bixverse/reference/rs_atac_closest_genes.md)
  **\[experimental\]** : The closest gene body to every region
- [`rs_atac_fragment_profiles()`](https://bixverse.github.io/bixverse/reference/rs_atac_fragment_profiles.md)
  **\[experimental\]** : TSS profiles and fragment length histograms per
  group of cells
- [`rs_atac_fragment_qc()`](https://bixverse.github.io/bixverse/reference/rs_atac_fragment_qc.md)
  **\[experimental\]** : Per-cell QC from a fragment file
- [`rs_atac_gene_activity_regions()`](https://bixverse.github.io/bixverse/reference/rs_atac_gene_activity_regions.md)
  **\[experimental\]** : Gene body plus promoter regions from a GTF
- [`rs_atac_genome_tiles()`](https://bixverse.github.io/bixverse/reference/rs_atac_genome_tiles.md)
  **\[experimental\]** : Fixed-width tiles over chromosomes
- [`rs_atac_merge_fragments()`](https://bixverse.github.io/bixverse/reference/rs_atac_merge_fragments.md)
  **\[experimental\]** : Merge fragment files into one indexed file
- [`rs_atac_overlaps_any()`](https://bixverse.github.io/bixverse/reference/rs_atac_overlaps_any.md)
  **\[experimental\]** : Flag regions that overlap any of another set
- [`rs_atac_peak_to_gene()`](https://bixverse.github.io/bixverse/reference/rs_atac_peak_to_gene.md)
  **\[experimental\]** : Peak to gene links over groups of cells
- [`rs_atac_read_bed()`](https://bixverse.github.io/bixverse/reference/rs_atac_read_bed.md)
  **\[experimental\]** : Read a BED file
- [`rs_atac_reduce_regions()`](https://bixverse.github.io/bixverse/reference/rs_atac_reduce_regions.md)
  **\[experimental\]** : Merge overlapping and abutting regions
- [`rs_atac_tss_positions()`](https://bixverse.github.io/bixverse/reference/rs_atac_tss_positions.md)
  **\[experimental\]** : TSS positions from a GTF
- [`rs_batch_silhouette_width()`](https://bixverse.github.io/bixverse/reference/rs_batch_silhouette_width.md)
  **\[experimental\]** : Calculate batch silhouette width from an
  embedding
- [`rs_bbknn()`](https://bixverse.github.io/bixverse/reference/rs_bbknn.md)
  **\[experimental\]** : BBKNN implementation in Rust
- [`rs_bbknn_filtering()`](https://bixverse.github.io/bixverse/reference/rs_bbknn_filtering.md)
  **\[experimental\]** : Reduce BBKNN results to the k nearest
  neighbours
- [`rs_blitzgsea_calibrate()`](https://bixverse.github.io/bixverse/reference/rs_blitzgsea_calibrate.md)
  **\[experimental\]** : Calibrate the blitzGSEA gamma null for a
  signature
- [`rs_blitzgsea_score()`](https://bixverse.github.io/bixverse/reference/rs_blitzgsea_score.md)
  **\[experimental\]** : Score gene sets against a calibrated blitzGSEA
  null
- [`rs_bonsai_layout()`](https://bixverse.github.io/bixverse/reference/rs_bonsai_layout.md)
  **\[experimental\]** : Lay out an existing Bonsai tree
- [`rs_bpca()`](https://bixverse.github.io/bixverse/reference/rs_bpca.md)
  **\[experimental\]** : Bayesian PCA on a matrix with missing values
- [`rs_calc_es()`](https://bixverse.github.io/bixverse/reference/rs_calc_es.md)
  **\[experimental\]** : Calculates the traditional GSEA enrichment
  score
- [`rs_calc_gsea_stat_cumulative_batch()`](https://bixverse.github.io/bixverse/reference/rs_calc_gsea_stat_cumulative_batch.md)
  **\[experimental\]** : Helper function to generate fgsea simple-based
  permutations
- [`rs_calc_gsea_stat_traditional_batch()`](https://bixverse.github.io/bixverse/reference/rs_calc_gsea_stat_traditional_batch.md)
  **\[experimental\]** : Helper function to generate traditional
  GSEA-based permutations
- [`rs_calc_gsea_stats()`](https://bixverse.github.io/bixverse/reference/rs_calc_gsea_stats.md)
  **\[experimental\]** : Rust implementation of the
  fgsea::calcGseaStat() function
- [`rs_calc_multi_level()`](https://bixverse.github.io/bixverse/reference/rs_calc_multi_level.md)
  **\[experimental\]** : Calculates p-values for pre-processed data
- [`rs_calc_norm_factors()`](https://bixverse.github.io/bixverse/reference/rs_calc_norm_factors.md)
  **\[experimental\]** : Calculate normalisation factors
- [`rs_cell_type_asw()`](https://bixverse.github.io/bixverse/reference/rs_cell_type_asw.md)
  **\[experimental\]** : Calculate cell type silhouette width from an
  embedding
- [`rs_cistarget()`](https://bixverse.github.io/bixverse/reference/rs_cistarget.md)
  **\[experimental\]** : Run CisTarget motif enrichment analysis
- [`rs_compare_knn()`](https://bixverse.github.io/bixverse/reference/rs_compare_knn.md)
  **\[experimental\]** : Helper to compare kNN graphs
- [`rs_constrained_page_rank()`](https://bixverse.github.io/bixverse/reference/rs_constrained_page_rank.md)
  **\[experimental\]** : Calculate a constrained page-rank score
- [`rs_constrained_page_rank_list()`](https://bixverse.github.io/bixverse/reference/rs_constrained_page_rank_list.md)
  **\[experimental\]** : Calculate a constrained page-rank score over a
  list.
- [`rs_contrastive_pca()`](https://bixverse.github.io/bixverse/reference/rs_contrastive_pca.md)
  **\[experimental\]** : Calculate the contrastive PCA
- [`rs_cor()`](https://bixverse.github.io/bixverse/reference/rs_cor.md)
  **\[experimental\]** : Calculate the column wise correlations.
- [`rs_cor2()`](https://bixverse.github.io/bixverse/reference/rs_cor2.md)
  **\[experimental\]** : Calculate the column wise correlations.
- [`rs_cor_upper_triangle()`](https://bixverse.github.io/bixverse/reference/rs_cor_upper_triangle.md)
  **\[experimental\]** : Calculate the column wise correlations and
  returns the upper triangle
- [`rs_cos()`](https://bixverse.github.io/bixverse/reference/rs_cos.md)
  **\[experimental\]** : Calculate the column wise cosine similarities
- [`rs_count_zeroes()`](https://bixverse.github.io/bixverse/reference/rs_count_zeroes.md)
  **\[experimental\]** : Helper to get zero stats from a given matrix
- [`rs_cov2cor()`](https://bixverse.github.io/bixverse/reference/rs_cov2cor.md)
  **\[experimental\]** : Calculates the correlation matrix from the
  co-variance matrix
- [`rs_covariance()`](https://bixverse.github.io/bixverse/reference/rs_covariance.md)
  **\[experimental\]** : Calculate the column-wise co-variance.
- [`rs_cpm()`](https://bixverse.github.io/bixverse/reference/rs_cpm.md)
  **\[experimental\]** : Counts per million
- [`rs_create_random_aucs()`](https://bixverse.github.io/bixverse/reference/rs_create_random_aucs.md)
  **\[experimental\]** : Create random AUCs
- [`rs_critval()`](https://bixverse.github.io/bixverse/reference/rs_critval.md)
  **\[experimental\]** : Calculate the critical value
- [`rs_critval_mat()`](https://bixverse.github.io/bixverse/reference/rs_critval_mat.md)
  **\[experimental\]** : Calculate the critical value
- [`rs_dense_to_upper_triangle()`](https://bixverse.github.io/bixverse/reference/rs_dense_to_upper_triangle.md)
  **\[experimental\]** : Generate a vector-based representation of the
  upper triangle of a matrix
- [`rs_differential_cor()`](https://bixverse.github.io/bixverse/reference/rs_differential_cor.md)
  **\[experimental\]** : Calculate the column wise differential
  correlation between two sets of data.
- [`rs_dist()`](https://bixverse.github.io/bixverse/reference/rs_dist.md)
  **\[experimental\]** : Calculate the pairwise column distance in a
  matrix
- [`rs_dsb()`](https://bixverse.github.io/bixverse/reference/rs_dsb.md)
  **\[experimental\]** : Run DSB normalisation on raw ADT counts
- [`rs_edger_binomial()`](https://bixverse.github.io/bixverse/reference/rs_edger_binomial.md)
  **\[experimental\]** : Run the edgeR quasi-binomial chain on pairs of
  counts
- [`rs_edger_ql()`](https://bixverse.github.io/bixverse/reference/rs_edger_ql.md)
  **\[experimental\]** : Run the edgeR quasi-likelihood chain on a count
  matrix
- [`rs_fast_auc()`](https://bixverse.github.io/bixverse/reference/rs_fast_auc.md)
  **\[experimental\]** : Fast AUC calculation
- [`rs_fast_cluster_sc()`](https://bixverse.github.io/bixverse/reference/rs_fast_cluster_sc.md)
  **\[experimental\]** : Runs fast clustering on the data
- [`rs_fast_ica()`](https://bixverse.github.io/bixverse/reference/rs_fast_ica.md)
  **\[experimental\]** : Run the Rust implementation of fast ICA.
- [`rs_fdr_adjustment()`](https://bixverse.github.io/bixverse/reference/rs_fdr_adjustment.md)
  **\[experimental\]** : Calculate a BH-based FDR
- [`rs_filter_by_expr()`](https://bixverse.github.io/bixverse/reference/rs_filter_by_expr.md)
  **\[experimental\]** : Filter lowly expressed genes
- [`rs_filter_onto_sim()`](https://bixverse.github.io/bixverse/reference/rs_filter_onto_sim.md)
  **\[experimental\]** : Filter the term similarities for a specific
  critical value
- [`rs_gene_trends()`](https://bixverse.github.io/bixverse/reference/rs_gene_trends.md)
  **\[experimental\]** : Fit Palantir gene trends over pseudotime
- [`rs_generate_bulk_rnaseq()`](https://bixverse.github.io/bixverse/reference/rs_generate_bulk_rnaseq.md)
  **\[experimental\]** : Generation of bulkRNAseq-like data with
  optional correlation structure
- [`rs_generate_ligand_target_influence()`](https://bixverse.github.io/bixverse/reference/rs_generate_ligand_target_influence.md)
  **\[experimental\]** : Generate the ligand to target influence
  matrices
- [`rs_geom_elim_fgsea_simple()`](https://bixverse.github.io/bixverse/reference/rs_geom_elim_fgsea_simple.md)
  **\[experimental\]** : Run fgsea simple method for gene ontology with
  elimination method
- [`rs_get_gs_indices()`](https://bixverse.github.io/bixverse/reference/rs_get_gs_indices.md)
  **\[experimental\]** : Helper function to rapidly retrieve the indices
  of the gene set members
- [`rs_gower_dist()`](https://bixverse.github.io/bixverse/reference/rs_gower_dist.md)
  **\[experimental\]** : Calculates the Gower distance for a given
  matrix
- [`rs_graph_connectivity()`](https://bixverse.github.io/bixverse/reference/rs_graph_connectivity.md)
  **\[experimental\]** : Calculate graph connectivity per cell type
- [`rs_graph_from_bytes()`](https://bixverse.github.io/bixverse/reference/rs_graph_from_bytes.md)
  **\[experimental\]** : Read a Rust neighbour graph back from bytes
- [`rs_graph_from_edges()`](https://bixverse.github.io/bixverse/reference/rs_graph_from_edges.md)
  **\[experimental\]** : Build a Rust neighbour graph from an edge list
- [`rs_graph_info()`](https://bixverse.github.io/bixverse/reference/rs_graph_info.md)
  **\[experimental\]** : Summary of a Rust neighbour graph
- [`rs_graph_leiden()`](https://bixverse.github.io/bixverse/reference/rs_graph_leiden.md)
  **\[experimental\]** : Leiden and Louvain clustering on a Rust
  neighbour graph
- [`rs_graph_to_bytes()`](https://bixverse.github.io/bixverse/reference/rs_graph_to_bytes.md)
  **\[experimental\]** : Serialise a Rust neighbour graph to bytes
- [`rs_graph_to_csr()`](https://bixverse.github.io/bixverse/reference/rs_graph_to_csr.md)
  **\[experimental\]** : Extract the CSR adjacency of a Rust neighbour
  graph
- [`rs_graph_to_edges()`](https://bixverse.github.io/bixverse/reference/rs_graph_to_edges.md)
  **\[experimental\]** : Flatten a Rust neighbour graph into an edge
  list
- [`rs_gse_geom_elim()`](https://bixverse.github.io/bixverse/reference/rs_gse_geom_elim.md)
  **\[experimental\]** : Run hypergeometric enrichment over the gene
  ontology
- [`rs_gse_geom_elim_list()`](https://bixverse.github.io/bixverse/reference/rs_gse_geom_elim_list.md)
  **\[experimental\]** : Run hypergeometric enrichment a list of target
  genes over the gene ontology
- [`rs_gsva()`](https://bixverse.github.io/bixverse/reference/rs_gsva.md)
  **\[experimental\]** : Rust version of the GSVA algorithm
- [`rs_gtf_gene_loci()`](https://bixverse.github.io/bixverse/reference/rs_gtf_gene_loci.md)
  **\[experimental\]** : Gene loci from a GTF
- [`rs_h5_attrs()`](https://bixverse.github.io/bixverse/reference/rs_h5_attrs.md)
  : Read the attributes of an HDF5 group or dataset into R
- [`rs_h5_ls()`](https://bixverse.github.io/bixverse/reference/rs_h5_ls.md)
  : List the members of an HDF5 group
- [`rs_h5_read()`](https://bixverse.github.io/bixverse/reference/rs_h5_read.md)
  : Read one HDF5 dataset into R
- [`rs_h5ad_data()`](https://bixverse.github.io/bixverse/reference/rs_h5ad_data.md)
  **\[experimental\]** : Load in h5ad data via Rust
- [`rs_h5ad_dimensions()`](https://bixverse.github.io/bixverse/reference/rs_h5ad_dimensions.md)
  **\[experimental\]** : Dimensions and storage layout of a count slot
  of an h5ad file
- [`rs_h5ad_frame()`](https://bixverse.github.io/bixverse/reference/rs_h5ad_frame.md)
  : Read an h5ad dataframe group into R
- [`rs_h5ad_frame_to_parquet()`](https://bixverse.github.io/bixverse/reference/rs_h5ad_frame_to_parquet.md)
  **\[experimental\]** : Write the obs or var dataframe of an h5ad file
  to Parquet
- [`rs_h5ad_raw_slot()`](https://bixverse.github.io/bixverse/reference/rs_h5ad_raw_slot.md)
  **\[experimental\]** : Detect which slot of an h5ad file holds raw
  integer counts
- [`rs_hamming_dist()`](https://bixverse.github.io/bixverse/reference/rs_hamming_dist.md)
  **\[experimental\]** : Calculates the Hamming distance between
  categorical columns
- [`rs_harmony()`](https://bixverse.github.io/bixverse/reference/rs_harmony.md)
  **\[experimental\]** : Harmony batch correction in Rust
- [`rs_harmony_v2()`](https://bixverse.github.io/bixverse/reference/rs_harmony_v2.md)
  **\[experimental\]** : Harmony batch correction in Rust (version 2)
- [`rs_hedges_g()`](https://bixverse.github.io/bixverse/reference/rs_hedges_g.md)
  **\[experimental\]** : Calculate the Hedge's G effect
- [`rs_hotspot_cluster_genes()`](https://bixverse.github.io/bixverse/reference/rs_hotspot_cluster_genes.md)
  **\[experimental\]** : Cluster the genes by Z-score together
- [`rs_hypergeom_test()`](https://bixverse.github.io/bixverse/reference/rs_hypergeom_test.md)
  **\[experimental\]** : Run a single hypergeometric test.
- [`rs_hypergeom_test_list()`](https://bixverse.github.io/bixverse/reference/rs_hypergeom_test_list.md)
  **\[experimental\]** : Run a hypergeometric test over a list of target
  genes
- [`rs_ica_iters()`](https://bixverse.github.io/bixverse/reference/rs_ica_iters.md)
  **\[experimental\]** : Run ICA over a given no_comp with random
  initialisations of w_init
- [`rs_ica_iters_cv()`](https://bixverse.github.io/bixverse/reference/rs_ica_iters_cv.md)
  **\[experimental\]** : Run ICA with cross-validation and random
  initialisation
- [`rs_importance_threshold()`](https://bixverse.github.io/bixverse/reference/rs_importance_threshold.md)
  **\[experimental\]** : SCENIC: Select TF-gene pairs by per-gene
  importance threshold
- [`rs_jaccard_row_integers()`](https://bixverse.github.io/bixverse/reference/rs_jaccard_row_integers.md)
  **\[experimental\]** : Calculate rapidly Jaccard similarities between
  rows
- [`rs_kbet()`](https://bixverse.github.io/bixverse/reference/rs_kbet.md)
  **\[experimental\]** : Calculate kBET type scores
- [`rs_knn_label_propagation()`](https://bixverse.github.io/bixverse/reference/rs_knn_label_propagation.md)
  **\[experimental\]** : kNN label propagation
- [`rs_knn_mat_to_edge_list()`](https://bixverse.github.io/bixverse/reference/rs_knn_mat_to_edge_list.md)
  **\[experimental\]** : Flatten kNN matrix to edge list
- [`rs_knn_mat_to_edge_pairs()`](https://bixverse.github.io/bixverse/reference/rs_knn_mat_to_edge_pairs.md)
  **\[experimental\]** : Flatten kNN matrix to edge pairs
- [`rs_lda()`](https://bixverse.github.io/bixverse/reference/rs_lda.md)
  **\[experimental\]** : Fit a latent Dirichlet allocation model to a
  document-term matrix
- [`rs_lda_k_sweep()`](https://bixverse.github.io/bixverse/reference/rs_lda_k_sweep.md)
  **\[experimental\]** : Fit LDA across a range of topic counts and
  score each fit
- [`rs_leiden_clustering()`](https://bixverse.github.io/bixverse/reference/rs_leiden_clustering.md)
  **\[experimental\]** : Rust implementation of Leiden and Louvain
  clustering
- [`rs_ligand_activity_scores()`](https://bixverse.github.io/bixverse/reference/rs_ligand_activity_scores.md)
  **\[experimental\]** : Calculate the NicheNet ligand activity scores
- [`rs_limma_voom()`](https://bixverse.github.io/bixverse/reference/rs_limma_voom.md)
  **\[experimental\]** : Run the limma linear model chain on a count
  matrix
- [`rs_lisi()`](https://bixverse.github.io/bixverse/reference/rs_lisi.md)
  **\[experimental\]** : Calculate LISI scores on any label
- [`rs_lm_activity()`](https://bixverse.github.io/bixverse/reference/rs_lm_activity.md)
  **\[experimental\]** : ULM / MLM activity scores (decoupler-style)
- [`rs_mad_outlier()`](https://bixverse.github.io/bixverse/reference/rs_mad_outlier.md)
  **\[experimental\]** : Calculate MAD outlier detection in Rust.
- [`rs_make_milor_nhoods()`](https://bixverse.github.io/bixverse/reference/rs_make_milor_nhoods.md)
  **\[experimental\]** : Generate the neighbourhoods akin to the miloR
  approach
- [`rs_mc_aucell()`](https://bixverse.github.io/bixverse/reference/rs_mc_aucell.md)
  **\[experimental\]** : Calculate AUCell in Rust (for meta cells)
- [`rs_mc_aucell_signed()`](https://bixverse.github.io/bixverse/reference/rs_mc_aucell_signed.md)
  **\[experimental\]** : Calculate AUCell delta scores of signed
  signatures (for meta cells)
- [`rs_mc_bonsai()`](https://bixverse.github.io/bixverse/reference/rs_mc_bonsai.md)
  **\[experimental\]** : Build a Bonsai tree from metacell counts
- [`rs_mc_dialogue()`](https://bixverse.github.io/bixverse/reference/rs_mc_dialogue.md)
  **\[experimental\]** : Run DIALOGUE over meta cells
- [`rs_mc_fit_residuals()`](https://bixverse.github.io/bixverse/reference/rs_mc_fit_residuals.md)
  **\[experimental\]** : Fits a residual model for meta cells
- [`rs_mc_hotspot_autocor()`](https://bixverse.github.io/bixverse/reference/rs_mc_hotspot_autocor.md)
  **\[experimental\]** : Calculate gene spatial auto-correlations (for
  meta cells)
- [`rs_mc_hotspot_gene_cor()`](https://bixverse.github.io/bixverse/reference/rs_mc_hotspot_gene_cor.md)
  **\[experimental\]** : Calculate gene to gene spatial correlations
  (for meta cells)
- [`rs_mc_hvg()`](https://bixverse.github.io/bixverse/reference/rs_mc_hvg.md)
  **\[experimental\]** : Meta cells highly variable genes
- [`rs_mc_lm_activity()`](https://bixverse.github.io/bixverse/reference/rs_mc_lm_activity.md)
  **\[experimental\]** : ULM / MLM activity scores (for meta cells)
- [`rs_mc_pca()`](https://bixverse.github.io/bixverse/reference/rs_mc_pca.md)
  **\[experimental\]** : PCA on MetaCells (sparse data)
- [`rs_mc_pca_residuals()`](https://bixverse.github.io/bixverse/reference/rs_mc_pca_residuals.md)
  **\[experimental\]** : Calculates PCA on Pearson residuals for meta
  cells
- [`rs_mc_residual_variance()`](https://bixverse.github.io/bixverse/reference/rs_mc_residual_variance.md)
  **\[experimental\]** : Residual variance and variable features for
  meta cells
- [`rs_mc_scenic()`](https://bixverse.github.io/bixverse/reference/rs_mc_scenic.md)
  **\[experimental\]** : SCENIC on MetaCells
- [`rs_mc_ucell()`](https://bixverse.github.io/bixverse/reference/rs_mc_ucell.md)
  **\[experimental\]** : Calculate UCell scores in Rust (for meta cells)
- [`rs_mc_vision()`](https://bixverse.github.io/bixverse/reference/rs_mc_vision.md)
  **\[experimental\]** : Calculate VISION pathway scores in Rust (for
  meta cells)
- [`rs_mc_vision_with_autocorrelation()`](https://bixverse.github.io/bixverse/reference/rs_mc_vision_with_autocorrelation.md)
  **\[experimental\]** : Calculate VISION pathway scores with
  auto-correlation (for meta cells)
- [`rs_meld_sc()`](https://bixverse.github.io/bixverse/reference/rs_meld_sc.md)
  **\[experimental\]** : Run MELD
- [`rs_metacell_compactness()`](https://bixverse.github.io/bixverse/reference/rs_metacell_compactness.md)
  **\[experimental\]** : Calculates the compactness of the MetaCells
  based on diffusion map coordinates
- [`rs_metacell_density()`](https://bixverse.github.io/bixverse/reference/rs_metacell_density.md)
  **\[experimental\]** : Calculates diffusion maps for density
  calculations for meta cells
- [`rs_metacell_separation()`](https://bixverse.github.io/bixverse/reference/rs_metacell_separation.md)
  **\[experimental\]** : Calculates the separation of the centroids of
  the MetaCells based on diffusion map coordinates.
- [`rs_milo_filter_nhoods()`](https://bixverse.github.io/bixverse/reference/rs_milo_filter_nhoods.md)
  **\[experimental\]** : Greedy set cover of the cells by the Milo
  neighbourhoods
- [`rs_milo_group_nhoods()`](https://bixverse.github.io/bixverse/reference/rs_milo_group_nhoods.md)
  **\[experimental\]** : Group differentially abundant Milo
  neighbourhoods
- [`rs_mitch_calc()`](https://bixverse.github.io/bixverse/reference/rs_mitch_calc.md)
  **\[experimental\]** : Calculate mitch enrichment leveraging Rust
  under the hood
- [`rs_mutual_info()`](https://bixverse.github.io/bixverse/reference/rs_mutual_info.md)
  **\[experimental\]** : Calculates the mutual information matrix
- [`rs_nebula_mc()`](https://bixverse.github.io/bixverse/reference/rs_nebula_mc.md)
  **\[experimental\]** : Fit the NEBULA negative binomial gamma mixed
  model over meta cells
- [`rs_nmf_consensus_bulk()`](https://bixverse.github.io/bixverse/reference/rs_nmf_consensus_bulk.md)
  **\[experimental\]** : Run consensus NMF on a bulk expression matrix
- [`rs_nmf_consensus_mc()`](https://bixverse.github.io/bixverse/reference/rs_nmf_consensus_mc.md)
  **\[experimental\]** : Run consensus NMF on MetaCells
- [`rs_nmf_k_sweep_bulk()`](https://bixverse.github.io/bixverse/reference/rs_nmf_k_sweep_bulk.md)
  **\[experimental\]** : Sweep k and report consensus stability against
  reconstruction error (bulk)
- [`rs_nmf_k_sweep_mc()`](https://bixverse.github.io/bixverse/reference/rs_nmf_k_sweep_mc.md)
  **\[experimental\]** : Sweep k and report consensus stability against
  reconstruction error
- [`rs_nmf_multi_bulk()`](https://bixverse.github.io/bixverse/reference/rs_nmf_multi_bulk.md)
  **\[experimental\]** : Run multiple NMF (HALS) restarts on a bulk
  expression matrix
- [`rs_nmf_multi_mc()`](https://bixverse.github.io/bixverse/reference/rs_nmf_multi_mc.md)
  **\[experimental\]** : Run multiple NMF (HALS) restarts on MetaCells
- [`rs_nmf_single_bulk()`](https://bixverse.github.io/bixverse/reference/rs_nmf_single_bulk.md)
  **\[experimental\]** : Run NMF (HALS) on a bulk expression matrix
  (single run)
- [`rs_nmf_single_mc()`](https://bixverse.github.io/bixverse/reference/rs_nmf_single_mc.md)
  **\[experimental\]** : Run NMF (HALS) on MetaCells
- [`rs_onto_semantic_sim()`](https://bixverse.github.io/bixverse/reference/rs_onto_semantic_sim.md)
  **\[experimental\]** : Calculate the semantic similarity in an
  ontology
- [`rs_onto_semantic_sim_mat()`](https://bixverse.github.io/bixverse/reference/rs_onto_semantic_sim_mat.md)
  **\[experimental\]** : Calculate the semantic similarity in an
  ontology
- [`rs_onto_sim_wang()`](https://bixverse.github.io/bixverse/reference/rs_onto_sim_wang.md)
  **\[experimental\]** : Calculate the Wang similarity for specific
  terms
- [`rs_onto_sim_wang_mat()`](https://bixverse.github.io/bixverse/reference/rs_onto_sim_wang_mat.md)
  **\[experimental\]** : Calculate the Wang similarity matrix for an
  ontology
- [`rs_ot_harmonic_sum()`](https://bixverse.github.io/bixverse/reference/rs_ot_harmonic_sum.md)
  **\[experimental\]** : Calculate the OT harmonic sum
- [`rs_paga()`](https://bixverse.github.io/bixverse/reference/rs_paga.md)
  **\[experimental\]** : Run PAGA over a kNN graph and a clustering
- [`rs_page_rank()`](https://bixverse.github.io/bixverse/reference/rs_page_rank.md)
  **\[experimental\]** : Rust version of calculating the personalised
  page rank
- [`rs_page_rank_parallel()`](https://bixverse.github.io/bixverse/reference/rs_page_rank_parallel.md)
  **\[experimental\]** : Calculate massively parallelised personalised
  page rank scores
- [`rs_pairwise_gene_cors_mc()`](https://bixverse.github.io/bixverse/reference/rs_pairwise_gene_cors_mc.md)
  **\[experimental\]** : Calculate the pairwise gene-correlation for
  meta cells
- [`rs_palantir()`](https://bixverse.github.io/bixverse/reference/rs_palantir.md)
  **\[experimental\]** : Run Palantir trajectory inference over a kNN
  graph
- [`rs_pcr()`](https://bixverse.github.io/bixverse/reference/rs_pcr.md)
  **\[experimental\]** : Principal component regression on batch
- [`rs_phyper()`](https://bixverse.github.io/bixverse/reference/rs_phyper.md)
  **\[experimental\]** : Calculate the hypergeometric test in Rust
- [`rs_pointwise_mutual_info()`](https://bixverse.github.io/bixverse/reference/rs_pointwise_mutual_info.md)
  **\[experimental\]** : Calculates the point wise mutual information
- [`rs_ppca()`](https://bixverse.github.io/bixverse/reference/rs_ppca.md)
  **\[experimental\]** : Probabilistic PCA on a matrix with missing
  values
- [`rs_prcomp()`](https://bixverse.github.io/bixverse/reference/rs_prcomp.md)
  **\[experimental\]** : Rust implementation of prcomp
- [`rs_prepare_gsva_gs()`](https://bixverse.github.io/bixverse/reference/rs_prepare_gsva_gs.md)
  **\[experimental\]** : Prepare a pathway list for GSVA
- [`rs_prepare_whitening()`](https://bixverse.github.io/bixverse/reference/rs_prepare_whitening.md)
  **\[experimental\]** : Prepare the data for whitening
- [`rs_random_svd()`](https://bixverse.github.io/bixverse/reference/rs_random_svd.md)
  **\[experimental\]** : Run randomised SVD over a matrix
- [`rs_range_norm()`](https://bixverse.github.io/bixverse/reference/rs_range_norm.md)
  **\[experimental\]** : Apply a range normalisation on a vector.
- [`rs_rank_matrix_col()`](https://bixverse.github.io/bixverse/reference/rs_rank_matrix_col.md)
  **\[experimental\]** : Gene rank matrix
- [`rs_rank_matrix_col_stable()`](https://bixverse.github.io/bixverse/reference/rs_rank_matrix_col_stable.md)
  **\[experimental\]** : Stable-gene rank matrix
- [`rs_rbf_function()`](https://bixverse.github.io/bixverse/reference/rs_rbf_function.md)
  **\[experimental\]** : Apply a Radial Basis Function
- [`rs_rbf_function_mat()`](https://bixverse.github.io/bixverse/reference/rs_rbf_function_mat.md)
  **\[experimental\]** : Apply a Radial Basis Function (to a matrix)
- [`rs_rbf_iterate_epsilons()`](https://bixverse.github.io/bixverse/reference/rs_rbf_iterate_epsilons.md)
  **\[experimental\]** : Helper to identify the right epsilon parameter
- [`rs_rbh_cor()`](https://bixverse.github.io/bixverse/reference/rs_rbh_cor.md)
  **\[experimental\]** : Generate reciprocal best hits based on
  correlations
- [`rs_rbh_sets()`](https://bixverse.github.io/bixverse/reference/rs_rbh_sets.md)
  **\[experimental\]** : Generate reciprocal best hits based on set
  similarities
- [`rs_read_tenx_h5_modality()`](https://bixverse.github.io/bixverse/reference/rs_read_tenx_h5_modality.md)
  **\[experimental\]** : Loads in a modality from a 10x h5 file
- [`rs_regulon_thresholds()`](https://bixverse.github.io/bixverse/reference/rs_regulon_thresholds.md)
  **\[experimental\]** : Derive the on/off threshold per regulon in Rust
- [`rs_remove_batch_effect()`](https://bixverse.github.io/bixverse/reference/rs_remove_batch_effect.md)
  **\[experimental\]** : Remove batch effects from a log-expression
  matrix
- [`rs_sample_ids_for_cell_types()`](https://bixverse.github.io/bixverse/reference/rs_sample_ids_for_cell_types.md)
  **\[experimental\]** : Helper function to generate sample identifiers
  based on cells
- [`rs_sc_infer_empty_droplets()`](https://bixverse.github.io/bixverse/reference/rs_sc_infer_empty_droplets.md)
  **\[experimental\]** : Identify the empty droplets from the
  per-barcode library sizes
- [`rs_sc_knn()`](https://bixverse.github.io/bixverse/reference/rs_sc_knn.md)
  **\[experimental\]** : Generates the kNN graph
- [`rs_sc_knn_graph()`](https://bixverse.github.io/bixverse/reference/rs_sc_knn_graph.md)
  **\[experimental\]** : Generates the neighbour graph
- [`rs_sc_knn_w_dist()`](https://bixverse.github.io/bixverse/reference/rs_sc_knn_w_dist.md)
  **\[experimental\]** : Generates the kNN graph with additional
  distances
- [`rs_sc_otsu_method()`](https://bixverse.github.io/bixverse/reference/rs_sc_otsu_method.md)
  **\[experimental\]** : Run Otsu's method
- [`rs_sc_type_assign_cells()`](https://bixverse.github.io/bixverse/reference/rs_sc_type_assign_cells.md)
  **\[experimental\]** : Per-cell ScType assignment with optional kNN
  smoothing
- [`rs_sc_type_assign_cells_graph()`](https://bixverse.github.io/bixverse/reference/rs_sc_type_assign_cells_graph.md)
  **\[experimental\]** : Assign ScType cell types per cell, smoothing
  over a Rust neighbour graph
- [`rs_sc_type_cluster_assignment()`](https://bixverse.github.io/bixverse/reference/rs_sc_type_cluster_assignment.md)
  **\[experimental\]** : Score the individual clusters based on ScType
- [`rs_scslide_diffusion_map()`](https://bixverse.github.io/bixverse/reference/rs_scslide_diffusion_map.md)
  **\[experimental\]** : Diffusion map over the samples
- [`rs_scslide_landmark_counts()`](https://bixverse.github.io/bixverse/reference/rs_scslide_landmark_counts.md)
  **\[experimental\]** : Landmark densities per sample from two
  embeddings
- [`rs_set_similarity()`](https://bixverse.github.io/bixverse/reference/rs_set_similarity.md)
  **\[experimental\]** : Set similarities
- [`rs_set_similarity_list()`](https://bixverse.github.io/bixverse/reference/rs_set_similarity_list.md)
  **\[experimental\]** : Set similarities over one list
- [`rs_set_similarity_list2()`](https://bixverse.github.io/bixverse/reference/rs_set_similarity_list2.md)
  **\[experimental\]** : Set similarities over two list
- [`rs_simple_and_multi_err()`](https://bixverse.github.io/bixverse/reference/rs_simple_and_multi_err.md)
  **\[experimental\]** : Calculates the simple and multi error for fgsea
  multi level
- [`rs_simulate_dropouts()`](https://bixverse.github.io/bixverse/reference/rs_simulate_dropouts.md)
  **\[experimental\]** : Sparsify bulkRNAseq like data
- [`rs_singscore_multi()`](https://bixverse.github.io/bixverse/reference/rs_singscore_multi.md)
  **\[experimental\]** : Rust version of singscore for many gene sets
- [`rs_singscore_permutation_test()`](https://bixverse.github.io/bixverse/reference/rs_singscore_permutation_test.md)
  **\[experimental\]** : Rust version of the singscore permutation test
- [`rs_singscore_single()`](https://bixverse.github.io/bixverse/reference/rs_singscore_single.md)
  **\[experimental\]** : Rust version of singscore for a single gene set
- [`rs_smooth_scores_knn()`](https://bixverse.github.io/bixverse/reference/rs_smooth_scores_knn.md)
  **\[experimental\]** : Smooth per-cell scores over a kNN graph
- [`rs_snf()`](https://bixverse.github.io/bixverse/reference/rs_snf.md)
  **\[experimental\]** : Similarity network fusion
- [`rs_snf_affinity_cat()`](https://bixverse.github.io/bixverse/reference/rs_snf_affinity_cat.md)
  **\[experimental\]** : Calculate the SNF affinity matrix for
  categorical values
- [`rs_snf_affinity_continuous()`](https://bixverse.github.io/bixverse/reference/rs_snf_affinity_continuous.md)
  **\[experimental\]** : Calculate the SNF affinity matrix for
  continuous values
- [`rs_snf_affinity_mixed()`](https://bixverse.github.io/bixverse/reference/rs_snf_affinity_mixed.md)
  **\[experimental\]** : Calculate the SNF affinity matrix for mixed
  values
- [`rs_sparse_dict_dgrdl()`](https://bixverse.github.io/bixverse/reference/rs_sparse_dict_dgrdl.md)
  **\[experimental\]** : Generate a sparse dictionary with DGRDL
- [`rs_sparse_dict_dgrdl_grid_search()`](https://bixverse.github.io/bixverse/reference/rs_sparse_dict_dgrdl_grid_search.md)
  **\[experimental\]** : Generate a sparse dictionary with DGRDL
- [`rs_spatial_fdr()`](https://bixverse.github.io/bixverse/reference/rs_spatial_fdr.md)
  **\[experimental\]** : Weighted Benjamini-Hochberg over overlapping
  neighbourhoods
- [`rs_spectral_clustering()`](https://bixverse.github.io/bixverse/reference/rs_spectral_clustering.md)
  **\[experimental\]** : Rust implementation of spectral clustering
- [`rs_spectral_clustering_sim()`](https://bixverse.github.io/bixverse/reference/rs_spectral_clustering_sim.md)
  **\[experimental\]** : Rust implementation of spectral clustering
- [`rs_split_cor_signs()`](https://bixverse.github.io/bixverse/reference/rs_split_cor_signs.md)
  **\[experimental\]** : Helper function to split correlation matrices
  by sign
- [`rs_ssgsea()`](https://bixverse.github.io/bixverse/reference/rs_ssgsea.md)
  **\[experimental\]** : Rust version of the ssGSEA algorithm
- [`rs_synthetic_sc_adt_with_cell_types()`](https://bixverse.github.io/bixverse/reference/rs_synthetic_sc_adt_with_cell_types.md)
  **\[experimental\]** : Generates synthetic ADT counts with defined
  cell types
- [`rs_synthetic_sc_cellsweep_data()`](https://bixverse.github.io/bixverse/reference/rs_synthetic_sc_cellsweep_data.md)
  **\[experimental\]** : Generates synthetic single cell counts with a
  planted ambient profile
- [`rs_synthetic_sc_data_with_cell_types()`](https://bixverse.github.io/bixverse/reference/rs_synthetic_sc_data_with_cell_types.md)
  **\[experimental\]** : Generates synthetic data for single cell
- [`rs_synthetic_sc_dialogue_data()`](https://bixverse.github.io/bixverse/reference/rs_synthetic_sc_dialogue_data.md)
  **\[experimental\]** : Generates synthetic data with a planted
  multicellular programme
- [`rs_tenx_frame_to_parquet()`](https://bixverse.github.io/bixverse/reference/rs_tenx_frame_to_parquet.md)
  **\[experimental\]** : Write the barcodes or features of a 10x h5 file
  to Parquet
- [`rs_tenx_h5_metadata()`](https://bixverse.github.io/bixverse/reference/rs_tenx_h5_metadata.md)
  : Version and dimensions of a 10x CellRanger h5 file
- [`rs_tied_diffusion_parallel()`](https://bixverse.github.io/bixverse/reference/rs_tied_diffusion_parallel.md)
  **\[experimental\]** : Calculate massively parallelised tied diffusion
  scores
- [`rs_tom()`](https://bixverse.github.io/bixverse/reference/rs_tom.md)
  **\[experimental\]** : Calculates the TOM over an affinity matrix
- [`rs_top_k_targets()`](https://bixverse.github.io/bixverse/reference/rs_top_k_targets.md)
  **\[experimental\]** : SCENIC: Select the Top TF \<\> Gene pairs
- [`rs_transfer_labels_symphony()`](https://bixverse.github.io/bixverse/reference/rs_transfer_labels_symphony.md)
  **\[experimental\]** : Transfer labels from a Symphony reference to a
  query via kNN vote
- [`rs_upper_triangle_to_dense()`](https://bixverse.github.io/bixverse/reference/rs_upper_triangle_to_dense.md)
  **\[experimental\]** : Reconstruct a matrix from a flattened upper
  triangle vector
- [`rs_upper_triangle_to_sparse()`](https://bixverse.github.io/bixverse/reference/rs_upper_triangle_to_sparse.md)
  **\[experimental\]** : Generate sparse data from an upper triangle
- [`rs_voom_normalise()`](https://bixverse.github.io/bixverse/reference/rs_voom_normalise.md)
  **\[experimental\]** : Voom-transform a count matrix
- [`rs_wnn()`](https://bixverse.github.io/bixverse/reference/rs_wnn.md)
  **\[experimental\]** : Run the weighted nearest neighbour algorithm
- [`rs_write_h5ad_plain()`](https://bixverse.github.io/bixverse/reference/rs_write_h5ad_plain.md)
  : Write a minimal h5ad file
- [`rs_write_tenx_h5()`](https://bixverse.github.io/bixverse/reference/rs_write_tenx_h5.md)
  **\[experimental\]** : Write a cells x features count matrix as a
  CellRanger style h5 file
