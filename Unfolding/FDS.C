// Standard library includes
#include <iomanip>
#include <iostream>
#include <sstream>

#include <algorithm>

// ROOT includes
#include "TCanvas.h"
#include "TLegend.h"

// STV analysis includes
#include "CrossSectionExtractor.hh"
#include "PGFPlotsDumpUtils.hh"
#include "PlotUtils.hh"
#include "SliceBinning.hh"
#include "SliceHistogram.hh"

#include "Functions.h"

void Unfolder(std::string XSEC_Config, std::string SLICE_Config) {

  // Make results in both Event Count units and then the XSec units
  std::vector<std::string> ResultTypes(1);
  ResultTypes[0] = "EventCountUnits";
  size_t nResultTypes = ResultTypes.size();

  // Make predictions in both AC smeared and truth distributions
  std::vector<std::string> SmearTypes(1);
  SmearTypes[0] = "Smeared";
  size_t nSmearTypes = SmearTypes.size();

  std::cout << "\nRunning Unfolder.C with options:" << std::endl;
  std::cout << "\tXSEC_Config: " << XSEC_Config << std::endl;
  std::cout << "\tSLICE_Config: " << SLICE_Config << std::endl;
  std::cout << "\n" << std::endl;

  // Use a CrossSectionExtractor object to handle the systematics and unfolding
  auto extr = std::make_unique< CrossSectionExtractor >( XSEC_Config );

  //Grab the systematics calculator from the extractor
  auto syst_calc = extr->get_syst_calc();

  // Plot slices of the unfolded result                                                                                                                                                                             
  auto* sb_ptr = new SliceBinning( SLICE_Config );
  auto& sb = *sb_ptr; 

  //========================================================================================================================================
  std::cout << "\n\nUnfolding -----------------" << std::endl;

  auto xsec = extr->get_unfolded_events();
  double conv_factor = extr->conversion_factor();
  std::cout << "Conversion factor:" << 1.0/conv_factor << std::endl;
  const auto& pred_map = extr->get_prediction_map();

  //========================================================================================================================================
  //Get the predictions

  // Get the tuned GENIE CV prediction in each true bin (including the
  // background true bins)
  TH1D* genie_cv_truth = syst_calc->cv_universe().hist_true_.get();
  
  int num_true_signal_bins = 0;
  for ( int t = 0; t < syst_calc->true_bins_.size(); ++t ) {
    const auto& tbin = syst_calc->true_bins_.at( t );
    if ( tbin.type_ == kSignalTrueBin ) ++num_true_signal_bins;
  }

  // Save the GENIE CV model (before A_C multiplication) using a column vector
  // of event counts
  TMatrixD genie_cv_truth_vec( num_true_signal_bins, 1 );
  for ( int b = 0; b < num_true_signal_bins; ++b ) {
    double true_evts = genie_cv_truth->GetBinContent( b + 1 );
    genie_cv_truth_vec( b, 0 ) = true_evts;
  }

  // Figure out if we are using fake data
  // If present, then get the fake data event counts in each true bin
  // (including the background true bins). We hope to approximately reproduce
  // these event counts in the signal true bins via unfolding the fake data.
  const auto& fake_data_univ = syst_calc->fake_data_universe();
  TH1D* fake_data_truth_hist = nullptr;

  bool using_fake_data = false;
  if ( fake_data_univ ) {
    using_fake_data = true;
    fake_data_truth_hist = fake_data_univ->hist_true_.get();
  }

  // Save the fake data truth (before A_C multiplication) using a column vector
  // of event counts
  TMatrixD fake_data_truth( num_true_signal_bins, 1 );
  if ( using_fake_data ) {
    for ( int b = 0; b < num_true_signal_bins; ++b ) {
      double true_evts = fake_data_truth_hist->GetBinContent( b + 1 );
      fake_data_truth( b, 0 ) = true_evts;
    }
  }

  //Grab the additional smearing matrix to apply to results:
  TMatrixD AC_matrix = *xsec.result_.add_smear_matrix_;

  //Smear GENIE CV truth
  TMatrixD genie_cv_truth_smeared( AC_matrix, TMatrixD::kMult, genie_cv_truth_vec );

  //Smear FDS
  TMatrixD fake_data_truth_smeared( AC_matrix, TMatrixD::kMult, fake_data_truth );

  //====================================================================================== 
  //Loop over all the prediction slices

  for ( size_t sl_idx = 0u; sl_idx < sb.slices_.size(); ++sl_idx ) {
    auto& Slice = sb.slices_.at( sl_idx );
    //The following line will fall over if several active variables are used per Slice
    auto& SliceVar = sb.slice_vars_.at( Slice.active_var_indices_.front() );

    std::string SliceVariableName = SliceVar.name_;
    SliceVariableName.erase(std::remove(SliceVariableName.begin(), SliceVariableName.end(), ' '), SliceVariableName.end());
    
    for (size_t iRT=0;iRT<nResultTypes;iRT++) {  
      std::string RT = ResultTypes[iRT];
      
      for (size_t iST=0;iST<nSmearTypes;iST++) {
	std::string ST = SmearTypes[iST];
	
	TMatrixD* GENIE_CV;
	TMatrixD* FDS;
	
	if (ST == "Smeared") {
	  GENIE_CV = &genie_cv_truth_smeared;
	  if (using_fake_data) FDS = &fake_data_truth_smeared;
	} else {
	  GENIE_CV = &genie_cv_truth_vec;
	  if (using_fake_data) FDS = &fake_data_truth;
	}
	
	for ( const auto& uc_pair : xsec.unfolded_cov_matrix_map_ ) {
	  const auto& uc_name = uc_pair.first;
	  const auto& uc_matrix = uc_pair.second;
	  
	  //if (!(uc_name == "total" || uc_name == "FDS_Uncer")) continue;
	  if (!(uc_name == "total")) continue;
	  
	  //====================================================================================== 
	  //Get the unfolded Slice Histogram	  

	  SliceHistogram* Slice_unf = SliceHistogram::make_slice_histogram( *xsec.result_.unfolded_signal_, Slice, uc_matrix.get() );
	  TH1* Slice_unf_hist = Slice_unf->hist_.get();
	  
	  //====================================================================================== 
	  //Get the MC Prediction
	  
	  SliceHistogram* slice_cv = SliceHistogram::make_slice_histogram( *GENIE_CV, Slice, nullptr );
	  TH1* genie_cv_slice = slice_cv->hist_.get();

	  //====================================================================================== 
	  //Get the FDS Prediction 
	  
	  SliceHistogram* slice_FDS = SliceHistogram::make_slice_histogram( *FDS, Slice, nullptr );
	  TH1* FDS_slice = slice_FDS->hist_.get();
	  
	  //====================================================================================== 
	  //Write to File

	  for (int iBin=1;iBin<=Slice_unf_hist->GetNbinsX();iBin++) {
	    std::cout << iBin << " " << std::setw(10) << Slice_unf_hist->GetBinContent(iBin) << " " << std::setw(10) << genie_cv_slice->GetBinContent(iBin) << " " << std::setw(10) << FDS_slice->GetBinContent(iBin) << std::endl;
	  }
	  
	}
      }
    }
  }

}

int main( int argc, char* argv[] ) {

  if ( argc != 4 ) {
    std::cout << "Usage: Unfolder.C XSEC_Config"
	      << " SLICE_Config OUTPUT_FILE";
    return 1;
  }

  std::string XSEC_Config( argv[1] );
  std::string SLICE_Config( argv[2] );
  std::string OutputFile( argv[3] );

  //Take the output directory from the file handed as the expected output
  //Only used for dumping to text or plot, if that option is requested in the hardcoded options at start of file
  std::string OutputDirectory = OutputFile.substr(0, OutputFile.find_last_of("/") + 1);
  std::string OutputFileName = OutputFile.substr(OutputFile.find_last_of("/") + 1);

  Unfolder(XSEC_Config, SLICE_Config);
  return 0;
}
