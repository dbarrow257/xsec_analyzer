source setup_stv.sh

./Scripts/FullAnalysis.sh -x ./Configs/xsec_config_DAG_1.0FOM.txt -o ./Output/UnfoldedCrossSection_CC2P_DAG_1.0FOM.root -u | tee ./Output/UnfoldedCrossSection_CC2P_DAG_1.0FOM.txt
./Scripts/FullAnalysis.sh -x ./Configs/xsec_config_DAG_2.5FOM.txt -o ./Output/UnfoldedCrossSection_CC2P_DAG_2.5FOM.root -u | tee ./Output/UnfoldedCrossSection_CC2P_DAG_2.5FOM.txt
./Scripts/FullAnalysis.sh -x ./Configs/xsec_config_DAG_10.0FOM.txt -o ./Output/UnfoldedCrossSection_CC2P_DAG_10.0FOM.root -u | tee ./Output/UnfoldedCrossSection_CC2P_DAG_10.0FOM.txt

./Scripts/FullAnalysis.sh -x ./Configs/xsec_config_WSVD_NoFilter.txt -o ./Output/UnfoldedCrossSection_CC2P_WSVD_NoFilter.root -u | tee ./Output/UnfoldedCrossSection_CC2P_WSVD_NoFilter.txt
./Scripts/FullAnalysis.sh -x ./Configs/xsec_config_WSVD_1stDeriv.txt -o ./Output/UnfoldedCrossSection_CC2P_WSVD_1stDeriv.root -u | tee ./Output/UnfoldedCrossSection_CC2P_WSVD_1stDeriv.txt
./Scripts/FullAnalysis.sh -x ./Configs/xsec_config_WSVD_2ndDeriv.txt -o ./Output/UnfoldedCrossSection_CC2P_WSVD_2ndDeriv.root -u | tee ./Output/UnfoldedCrossSection_CC2P_WSVD_2ndDeriv.txt
