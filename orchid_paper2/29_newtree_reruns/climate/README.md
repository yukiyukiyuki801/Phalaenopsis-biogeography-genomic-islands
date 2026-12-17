# Node age vs glacial climate on the new nuclear BEAST tree (2026-12-16)

Trees: 24_rad_beast_orc_nuclear/final_summary/tree_summaries/orc_nuclear_{givnish,zhang}_{100_posterior,mcc}_ingroup.newick,
linked in trees/ under the file names scripts/111b_node_climate_association_v2.sbatch expects.
Command: sbatch --partition=ycga,ycga_long scripts/111b_node_climate_association_v2.sbatch $PWD/29_newtree_reruns/climate/trees $PWD/29_newtree_reruns/climate/node_climate_v2
(job 17569355; settings unchanged: LR04 MIS classes, local W = 100 kyr null, 49,999 null lags).
Figures: python3 scripts/114b_plot_node_climate_v2.py 29_newtree_reruns/climate/node_climate_v2.
Power: python3 scripts/175_glacial_test_power.py node_climate_v2/tables power/glacial_test_power_newtree.tsv 300 1000.

Primary test (all nodes, glacial share): Zhang observed 0.463 vs null 0.467, p(enriched) = 0.71;
Givnish 0.467 vs 0.465, p = 0.43.  Median 95% node-age range 785 kyr (Givnish), 856 kyr (Zhang).
Power with observed dating error = 0 for every q (0.25-1.0) in both calibrations; with exact ages
0.54/0.63 (q = 0.25) and >= 0.96 (q >= 0.5).  The test is uninformative; report in Appendix.
