"""
@brief: dirty skimmer, starting from Stephan's skim -> use Ions & Co
@vale: used for skimming of protons/ions

"""
from sys import argv
import numpy as np
import math
#from xrd_utils import isfile
from os.path import isdir, abspath
from os import remove, mkdir, system as os_call
from glob import glob
from argparse import ArgumentParser
from itertools import product as iproduct
from array import array
from scipy.optimize import minimize
from scipy.optimize import curve_fit

# ML tools allocation
from dampeapi import DampeApi
from dampe_bgo_sat_api import DampeBgoApi

import ROOT
from ROOT import gSystem, gROOT, TChain, TMath
from ROOT import TFile, TTree, TVector3
from ROOT import TH1D, TH2D, TGraphAsymmErrors

gSystem.Load("libDmpEvent.so")
gSystem.Load("libDmpEventFilter.so")
gSystem.Load("libDmpKernel.so")
gSystem.Load("libDmpService.so")

import DMPSW ##
from ROOT import DmpChain, DmpFilterOrbit, DmpPsdBase, DmpVSvc, DmpRunMetadata, DmpStkClusterEtaCorrection

# from ROOT import *
from datetime import datetime
start=datetime.now()

mc_pdg_particle_id = 100001 # Deuteron
e_min = 8. # GeV
delta_theta_max = 25. # Degrees

# Modified Sigmoid function
def modified_sigmoid(x, E0, Ymin, Ymax, Xmid, Slope):
    return Ymin + E0 * x + (Ymax - Ymin - E0 * x) / (1 + np.exp(-(x - Xmid) / Slope))

def modified_DepEnergy_Dev(x, A, Sigma, bkg):
    return A * np.exp(-x/Sigma) + bkg

def Mod_Sigmoid_Percentile(x, Xmid, Slope):
    return 1 / (1 + np.exp(-(x - Xmid) / Slope))

def get_prior_flux_weight(E, gamma, Emin=1e1, Emax=1e7):
    norm = (gamma - 1.) * math.log(Emax / Emin) / (math.pow(Emin, 1. - gamma) - math.pow(Emax, 1. - gamma))
    return norm * math.pow(E, 1. - gamma)

def fill_mc_histos(idx, etot, etot_truth, theta_truth, gamma, good_event, h_truth, h_matrix, h_weight, h_truth_weight, h_truth_theta, h_good, h_bad):
    weight = get_prior_flux_weight(etot_truth, gamma)
    h_truth[idx].Fill(etot_truth)
    h_matrix[idx].Fill(etot_truth, etot)
    h_weight[idx].Fill(etot, weight)
    h_truth_weight[idx].Fill(etot_truth, weight)
    h_truth_theta[idx].Fill(etot_truth, theta_truth)
    if good_event:   h_good[idx].Fill(etot)
    else:            h_bad[idx].Fill(etot)

def mc_particle(mc_particle_name):
    particles = {"p":[2212, 1], "Deuteron":[1000010020,1],"He4":[1000020040, 2],"He3":[1000020030, 2]}
    try:
        particles[mc_particle_name]
    except:
        print "Error! Wrong particle name given in arguments, check among those available\n"
        pass
    return particles[mc_particle_name]

def main(args=None):
    parser = ArgumentParser(usage="Usage: %(prog)s [options]", description="run dirty skimmer (for e/gamma)")
    parser.add_argument("-i","--input",dest='input', help='the input files to be processed ')
    parser.add_argument("-v","--verbose", action='store_true', default=False, dest='verbose', help='run in high verbosity mode')
    parser.add_argument("-q","--quiet", action='store_true', default=False, dest='quiet', help='suppress a lot of output, quiet mode')
    #parser.add_argument("-f","--fileMode",default=False, action="store_true", dest='FileMode', help='use this flag to pass textfile with file names to tool')
    parser.add_argument("-o","--diagnostics_output",default="diagnostics.root", type=str, dest='diag_output', help='name of diagnostics file to be written')
    parser.add_argument("-O","--output",default="skimmed_data/", type=str, dest='output', help='name of output directory')
    parser.add_argument("-s","--skimFile",default="skim_out.root", type=str, dest='skimFile', help='skim files for roofit')
    parser.add_argument("-e","--text_output_missing",default="livetime_missing.txt", type=str, dest='txt_output_missing', help='name of text output file with missing runs')
    parser.add_argument("-mc",default=False, action="store_true", dest='mc', help='use this flag for MC data')
    parser.add_argument("-pid", "--mc_particle_name", default="p", type=str, dest="mc_particle_name", help="particle simulated in the MC file you want to skim, e.g.[p, He, C, N, O, F, Ne, na, Mg, Al, Si, Fe]")
    parser.add_argument("-data",default=False, action="store_true", dest='data', help='use data and output .root ')
    parser.add_argument("-skim",default=False, action="store_true", dest='skim', help='active for skim')
    opts = parser.parse_args(args)

    verbosity = 2002 # ignore ROOT warnings
    if opts.verbose:   verbosity = 1000
    if opts.quiet:     verbosity = 3003
    if opts.mc: 
        mc_pdg_particle_id = mc_particle(opts.mc_particle_name)[0]
        mc_particle_Z      = mc_particle(opts.mc_particle_name)[1]
        print("mc_pdg_particle_id {}, mc_particle_Z {}".format(mc_pdg_particle_id, mc_particle_Z))

    inputfile = opts.input
    print '====> reading files in  ... ', inputfile
    stream_name = "ions"
    oout_text_skim = opts.skimFile    
    pevspace_api        = DampeApi()
    bgo_api             = DampeBgoApi()
    bgo_api_quench      = DampeBgoApi()
    ################################################################################## 
    ################## create skim file AND Branches  ############################### 
    ##################################################################################  
    root_dir = abspath(opts.output)
    print " skimming files "
    print '* * will create output here: %s'%root_dir
    if not isdir(root_dir): mkdir(root_dir)
    file_skim_out = root_dir+'/'+oout_text_skim
    print 'skim output file' , file_skim_out
    tf_skim = TFile(file_skim_out,"RECREATE") 
    tf_skim.cd()
    newtree = TTree("newtree","DAMPE Skimed data")
    nlayer_bgo = 14
    nlayer_psd = 2
    nlayer_stk = 6
    nselec_cut = 11 # first 5 cuts are standard, then analysis cuts

    #### MC
    if opts.mc:
        fMC_EnergyT       = array('d', [ -999. ] );      newtree.Branch("MC_EnergyT",fMC_EnergyT,"MC_EnergyT/D")
        fMC_theta         = array('d', [ -999. ] );      newtree.Branch("MC_theta",fMC_theta,"MC_theta/D")
        fMC_phi           = array('d', [ -999. ] );      newtree.Branch("MC_phi"  ,fMC_phi  ,"MC_phi/D")
        fMC_stopZ         = array('d', [ -99999. ] );    newtree.Branch("MC_stopZ",fMC_stopZ,"MC_stopZ/D")
        fMC_stopX         = array('d', [ -99999. ] );    newtree.Branch("MC_stopX",fMC_stopX,"MC_stopX/D")
        fMC_stopY         = array('d', [ -99999. ] );    newtree.Branch("MC_stopY",fMC_stopY,"MC_stopY/D")
        fMC_ParID         = array('i', [ -9 ] );         newtree.Branch("MC_ParID",fMC_ParID,"MC_ParID/I")
        fMC_Sec_N         = array('i', [ -9 ] );         newtree.Branch("MC_Sec_N",fMC_Sec_N,"MC_Sec_N/I")
        # fMC_Sec_E         = ROOT.std.vector('double')(); newtree.Branch("MC_Sec_E",fMC_Sec_E)
        fMC_Sec_E         = array('d', [ -999. ] );      newtree.Branch("MC_Sec_E",fMC_Sec_E,"MC_Sec_E/D")
        
        fMC_Ine_Depth     = array('d', [ -999. ] );      newtree.Branch("MC_Ine_Depth",fMC_Ine_Depth,"MC_Ine_Depth/D")
        fMC_Ine_Vol       = array('i', [ -9 ] );         newtree.Branch("MC_Ine_Vol",fMC_Ine_Vol,"MC_Ine_Vol/I")
        fBGO_EnergyG_Quench                = array('d', [ -999. ]);      newtree.Branch("BGO_EnergyG_Quench"              , fBGO_EnergyG_Quench               ,"BGO_EnergyG_Quench/D")    
        fBGO_EnergyG_SatCorr_Quench        = array('d', 2*[ -999. ]);    newtree.Branch("BGO_EnergyG_SatCorr_Quench"      , fBGO_EnergyG_SatCorr_Quench       ,"BGO_EnergyG_SatCorr_Quench[2]/D")
        fBGO_EnergyG_MLSatCorr_Quench      = array('d', 2*[ -999. ]);    newtree.Branch("BGO_EnergyG_MLSatCorr_Quench"    , fBGO_EnergyG_MLSatCorr_Quench     ,"BGO_EnergyG_MLSatCorr_Quench[2]/D")
        fBGO_ShowerAxis_Xproj_toBot_Truth  = array('d', [ -999. ] );     newtree.Branch("BGO_ShowerAxis_Xproj_toBot_Truth", fBGO_ShowerAxis_Xproj_toBot_Truth ,"BGO_ShowerAxis_Xproj_toBot_Truth/D")
        fBGO_ShowerAxis_Yproj_toBot_Truth  = array('d', [ -999. ] );     newtree.Branch("BGO_ShowerAxis_Yproj_toBot_Truth", fBGO_ShowerAxis_Yproj_toBot_Truth ,"BGO_ShowerAxis_Yproj_toBot_Truth/D")
        fBGO_ShowerAxis_Xproj_toTop_Truth  = array('d', [ -999. ] );     newtree.Branch("BGO_ShowerAxis_Xproj_toTop_Truth", fBGO_ShowerAxis_Xproj_toTop_Truth ,"BGO_ShowerAxis_Xproj_toTop_Truth/D")
        fBGO_ShowerAxis_Yproj_toTop_Truth  = array('d', [ -999. ] );     newtree.Branch("BGO_ShowerAxis_Yproj_toTop_Truth", fBGO_ShowerAxis_Yproj_toTop_Truth ,"BGO_ShowerAxis_Yproj_toTop_Truth/D")

    #### PSD
    fPSD_EnergyG                   = array('d', [ -999. ] );      newtree.Branch("PSD_EnergyG" , fPSD_EnergyG , "PSD_EnergyG/D")
    fPSD_X_Energy                  = array('d', 2*[ -999.] );     newtree.Branch('PSD_X_Energy', fPSD_X_Energy, 'PSD_X_Energy[2]/D')
    fPSD_Y_Energy                  = array('d', 2*[ -999.] );     newtree.Branch('PSD_Y_Energy', fPSD_Y_Energy, 'PSD_Y_Energy[2]/D')
    fPSD_X_Energy_corr             = array('d', 2*[ -999.] );     newtree.Branch('PSD_X_Energy_corr', fPSD_X_Energy_corr, 'PSD_X_Energy_corr[2]/D')
    fPSD_Y_Energy_corr             = array('d', 2*[ -999.] );     newtree.Branch('PSD_Y_Energy_corr', fPSD_Y_Energy_corr, 'PSD_Y_Energy_corr[2]/D')
    fPSD_X_CenterPos               = array('d', 2*[ -999.] );     newtree.Branch("PSD_X_CenterPos",fPSD_X_CenterPos,"PSD_X_CenterPos[2]/D")
    fPSD_Y_CenterPos               = array('d', 2*[ -999.] );     newtree.Branch("PSD_Y_CenterPos",fPSD_Y_CenterPos,"PSD_Y_CenterPos[2]/D")
    fPSD_Y_HitTrackX               = array('d', 2*[ -999.] );     newtree.Branch("PSD_Y_HitTrackX",fPSD_Y_HitTrackX,"PSD_Y_HitTrackX[2]/D")
    fPSD_X_HitTrackY               = array('d', 2*[ -999.] );     newtree.Branch("PSD_X_HitTrackY",fPSD_X_HitTrackY,"PSD_X_HitTrackY[2]/D")
    fPSD_X_pathlength              = array('d', 2*[ -999.] );     newtree.Branch("PSD_X_pathlength",fPSD_X_pathlength,"PSD_X_pathlength[2]/D")
    fPSD_Y_pathlength              = array('d', 2*[ -999.] );     newtree.Branch("PSD_Y_pathlength",fPSD_Y_pathlength,"PSD_Y_pathlength[2]/D")
    fPSD_X_Charge                  = array('d', 2*[-999.]);       newtree.Branch("PSD_X_Charge", fPSD_X_Charge, "PSD_X_Charge[2]/D")
    fPSD_Y_Charge                  = array('d', 2*[-999.]);       newtree.Branch("PSD_Y_Charge", fPSD_Y_Charge, "PSD_Y_Charge[2]/D")
    fPSD_nhits                     = array('i', [ 0 ] );          newtree.Branch("PSD_nhits",fPSD_nhits,"PSD_nhits/I")
    fPSD_X_Emax_global             = array('d', [ -999.] );       newtree.Branch("PSD_X_Emax_global",fPSD_X_Emax_global,"PSD_X_Emax_global/D")
    fPSD_Y_Emax_global             = array('d', [ -999.] );       newtree.Branch("PSD_Y_Emax_global",fPSD_Y_Emax_global,"PSD_Y_Emax_global/D")
    fPSD_X_Emax_layer              = array('d', 2*[-999.] );      newtree.Branch('PSD_X_Emax_layer', fPSD_X_Emax_layer, 'PSD_X_Emax_layer[2]/D')
    fPSD_Y_Emax_layer              = array('d', 2*[-999.] );      newtree.Branch('PSD_Y_Emax_layer', fPSD_Y_Emax_layer, 'PSD_Y_Emax_layer[2]/D')
    fPSD_X_Emax_pos                = array('d', 2*[-999.]);       newtree.Branch("PSD_X_Emax_pos",fPSD_X_Emax_pos,"PSD_X_Emax_pos[2]/D")
    fPSD_Y_Emax_pos                = array('d', 2*[-999.]);       newtree.Branch("PSD_Y_Emax_pos",fPSD_Y_Emax_pos,"PSD_Y_Emax_pos[2]/D")
    fPSD_X_STK_pos                 = array('d', 2*[-999.]);       newtree.Branch("PSD_X_STK_pos",fPSD_X_STK_pos,"PSD_X_STK_pos[2]/D")
    fPSD_Y_STK_pos                 = array('d', 2*[-999.]);       newtree.Branch("PSD_Y_STK_pos",fPSD_Y_STK_pos,"PSD_Y_STK_pos[2]/D")
    fPSD_Y_Eloss                   = array('d', [-999.]);         newtree.Branch("PSD_Y_Eloss",fPSD_Y_Eloss,"PSD_Y_Eloss/D")
    fPSD_X_Eloss                   = array('d', [-999.]);         newtree.Branch("PSD_X_Eloss",fPSD_X_Eloss,"PSD_X_Eloss/D")
    fPSD_LayerAverage_Charge       = array('d', [-999.]);         newtree.Branch("PSD_LayerAverage_Charge",fPSD_LayerAverage_Charge,"PSD_LayerAverage_Charge/D")
    fPSD_PathAverage_Charge        = array('d', [-999.]);         newtree.Branch("PSD_PathAverage_Charge" ,fPSD_PathAverage_Charge ,"PSD_PathAverage_Charge/D")
    fPSD_PathWeighted_Charge       = array('d', [-999.]);         newtree.Branch("PSD_PathWeighted_Charge",fPSD_PathWeighted_Charge,"PSD_PathWeighted_Charge/D")
    #### STK
    fSTK_X_ADC                     = array('d', 6*[ -999. ] );     newtree.Branch("STK_X_ADC",fSTK_X_ADC,"STK_X_ADC[6]/D")
    fSTK_Y_ADC                     = array('d', 6*[ -999. ] );     newtree.Branch("STK_Y_ADC",fSTK_Y_ADC,"STK_Y_ADC[6]/D")
    fSTK_X_ADC_etaCorr             = array('d', 6*[ -999. ] );     newtree.Branch("STK_X_ADC_etaCorr",fSTK_X_ADC_etaCorr,"STK_X_ADC_etaCorr[6]/D")
    fSTK_Y_ADC_etaCorr             = array('d', 6*[ -999. ] );     newtree.Branch("STK_Y_ADC_etaCorr",fSTK_Y_ADC_etaCorr,"STK_Y_ADC_etaCorr[6]/D")
    fSTK_X_position                = array('d', 6*[ -999. ] );     newtree.Branch("STK_X_position",fSTK_X_position,"STK_X_position[6]/D")
    fSTK_Y_position                = array('d', 6*[ -999. ] );     newtree.Branch("STK_Y_position",fSTK_Y_position,"STK_Y_position[6]/D")
    fSTK_X_Charge_etaCorr          = array('d', [ -999. ] );       newtree.Branch("STK_X_Charge_etaCorr",fSTK_X_Charge_etaCorr,"STK_X_Charge_etaCorr/D")
    fSTK_Y_Charge_etaCorr          = array('d', [ -999. ] );       newtree.Branch("STK_Y_Charge_etaCorr",fSTK_Y_Charge_etaCorr,"STK_Y_Charge_etaCorr/D")
    fSTK_Charge_etaCorr_avg        = array('d', [ -999. ] );       newtree.Branch("STK_Charge_etaCorr_avg",fSTK_Charge_etaCorr_avg,"STK_Charge_etaCorr_avg/D")
    fSTK_ntracks                   = array('i', [ -999 ] );        newtree.Branch("STK_ntracks",fSTK_ntracks,"STK_ntracks/I")
    fSTK_nclusters                 = array('i', [ -999 ] );        newtree.Branch("STK_nclusters",fSTK_nclusters,"STK_nclusters/I")
    fSTK_trackIP                   = array('d', 3*[ -999. ] );     newtree.Branch("STK_trackIP",fSTK_trackIP,"STK_trackIP[3]/D")
    fSTK_trackDirection            = array('d', 2*[ -999. ] );     newtree.Branch("STK_trackDirection",fSTK_trackDirection,"STK_trackDirection[2]/D")
    fSTK_vertexPrediction          = array('d', [ -999. ] );       newtree.Branch("STK_vertexPrediction",fSTK_vertexPrediction,"STK_vertexPrediction/D")
    fSTK_theta                     = array('d', [-999.]);          newtree.Branch("STK_theta",fSTK_theta,"STK_theta/D")
    fSTK_cluster_H                 = ROOT.std.vector('double')();  newtree.Branch("STK_cluster_H",fSTK_cluster_H)
    fSTK_cluster_plane             = ROOT.std.vector('int')();     newtree.Branch("STK_cluster_plane",fSTK_cluster_plane)
    #### BGO
    fBGO_MIP                           = array('i', [ 0 ] );         newtree.Branch("BGO_MIP",fBGO_MIP,"BGO_MIP/I")
    fBGO_HET                           = array('i', [ 0 ] );         newtree.Branch("BGO_HET",fBGO_HET,"BGO_HET/I")
    fBGO_LET                           = array('i', [ 0 ] );         newtree.Branch("BGO_LET",fBGO_LET,"BGO_LET/I")
    fBGO_UBT                           = array('i', [ 0 ] );         newtree.Branch("BGO_UBT",fBGO_UBT,"BGO_UBT/I")
    fBGO_Layer_Energy                  = array('d', 14*[ -999.] );   newtree.Branch("BGO_Layer_Energy",fBGO_Layer_Energy,"BGO_Layer_Energy[14]/D")
    fBGO_Layer_Hits                    = array('i', 14*[ -999 ] );   newtree.Branch("BGO_Layer_Hits",fBGO_Layer_Hits,"BGO_Layer_Hits[14]/I")
    fBGO_Bar_Total                     = array('i', [ -999 ] );      newtree.Branch("BGO_Bar_Total",fBGO_Bar_Total,"BGO_Bar_Total/I")
    fBGO_Bar_Energy                    = array('d', 308*[ 0. ] );    newtree.Branch("BGO_Bar_Energy",fBGO_Bar_Energy,"BGO_Bar_Energy[308]/D")
    fBGO_Xtr                           = array('d',  [-999.]);       newtree.Branch("BGO_xtr",fBGO_Xtr,"BGO_xtr/D")
    fBGO_theta                         = array('d', [-999.]);        newtree.Branch("BGO_theta",fBGO_theta,"BGO_theta/D")
    fBGO_phi                           = array('d', [-999.]);        newtree.Branch("BGO_phi",fBGO_phi,"BGO_phi/D")

    fBGO_EnergyG                       = array('d', [ -999. ] );     newtree.Branch("BGO_EnergyG"                     , fBGO_EnergyG                      ,"BGO_EnergyG/D")
    fBGO_EnergyG_SatCorr               = array('d', 2*[ -999. ] );   newtree.Branch("BGO_EnergyG_SatCorr"             , fBGO_EnergyG_SatCorr              ,"BGO_EnergyG_SatCorr[2]/D")
    fBGO_EnergyG_MLSatCorr             = array('d', 2*[ -999. ] );   newtree.Branch("BGO_EnergyG_MLSatCorr"           , fBGO_EnergyG_MLSatCorr            ,"BGO_EnergyG_MLSatCorr[2]/D")
    fBGO_ShowerAxis_Xproj_toBot_Reco   = array('d', [ -999. ] );     newtree.Branch("BGO_ShowerAxis_Xproj_toBot_Reco" , fBGO_ShowerAxis_Xproj_toBot_Reco  ,"BGO_ShowerAxis_Xproj_toBot_Reco/D")
    fBGO_ShowerAxis_Yproj_toBot_Reco   = array('d', [ -999. ] );     newtree.Branch("BGO_ShowerAxis_Yproj_toBot_Reco" , fBGO_ShowerAxis_Yproj_toBot_Reco  ,"BGO_ShowerAxis_Yproj_toBot_Reco/D")
    fBGO_ShowerAxis_Xproj_toTop_Reco   = array('d', [ -999. ] );     newtree.Branch("BGO_ShowerAxis_Xproj_toTop_Reco" , fBGO_ShowerAxis_Xproj_toTop_Reco  ,"BGO_ShowerAxis_Xproj_toTop_Reco/D")
    fBGO_ShowerAxis_Yproj_toTop_Reco   = array('d', [ -999. ] );     newtree.Branch("BGO_ShowerAxis_Yproj_toTop_Reco" , fBGO_ShowerAxis_Yproj_toTop_Reco  ,"BGO_ShowerAxis_Yproj_toTop_Reco/D")
    fBGO_ShowerAxis_Energy             = array('d', 14*[0.] );       newtree.Branch("BGO_ShowerAxis_Energy"           , fBGO_ShowerAxis_Energy            ,"BGO_ShowerAxis_Energy[14]/D")
    fBGO_ShowerAxis_Change             = array('d', 14*[0.] );       newtree.Branch("BGO_ShowerAxis_Change"           , fBGO_ShowerAxis_Change            ,"BGO_ShowerAxis_Change[14]/D")
    fBGO_ShowerAxis_Accumu             = array('d', 14*[0.] );       newtree.Branch("BGO_ShowerAxis_Accumu"           , fBGO_ShowerAxis_Accumu            ,"BGO_ShowerAxis_Accumu[14]/D")
    fBGO_ShowerAxis_Accumu_err         = array('d', 14*[0.] )

    fBGO_theta_phi_Err                = array('d', 2*[-999.]);       newtree.Branch("BGO_theta_phi_Err"    , fBGO_theta_phi_Err    , "BGO_theta_phi_Err[2]/D")
    fBGO_ReducedChi2                  = array('d', [-999.]);         newtree.Branch("BGO_ReducedChi2"      , fBGO_ReducedChi2      , "BGO_ReducedChi2/D")
    fBGO_Chi2_XZ_YZ                   = array('d', 2*[-999.]);       newtree.Branch("BGO_Chi2_XZ_YZ"       , fBGO_Chi2_XZ_YZ       , "BGO_Chi2_XZ_YZ[2]/D")
    fBGO_NDF_XZ_YZ                    = array('d', 2*[-999.]);       newtree.Branch("BGO_NDF_XZ_YZ"        , fBGO_NDF_XZ_YZ        , "BGO_NDF_XZ_YZ[2]/D")
    fBGO_RMS2                         = array('d', 14*[-999.]);      newtree.Branch("BGO_RMS2"             , fBGO_RMS2             , "BGO_RMS2[14]/D")
    fBGO_CoG                          = array('d', 14*[-999.]);      newtree.Branch("BGO_CoG"              , fBGO_CoG              , "BGO_CoG[14]/D")
    fBGO_CoGZ_XY                      = array('d', 2*[-999.]);       newtree.Branch("BGO_CoGZ_XY"          , fBGO_CoGZ_XY          , "BGO_CoGZ_XY[2]/D")
    fBGO_trackIP                      = array('d', 3*[-999.]);       newtree.Branch("BGO_trackIP"          , fBGO_trackIP          , "BGO_trackIP[3]/D")
    fBGO_slope_XZ_err                 = array('d', 2*[-999.]);       newtree.Branch("BGO_slope_XZ_err"     , fBGO_slope_XZ_err     , "BGO_slope_XZ_err[2]/D")
    fBGO_slope_YZ_err                 = array('d', 2*[-999.]);       newtree.Branch("BGO_slope_YZ_err"     , fBGO_slope_YZ_err     , "BGO_slope_YZ_err[2]/D")
    fBGO_intercept_XZ_err             = array('d', 2*[-999.]);       newtree.Branch("BGO_intercept_XZ_err" , fBGO_intercept_XZ_err , "BGO_intercept_XZ_err[2]/D")
    fBGO_intercept_YZ_err             = array('d', 2*[-999.]);       newtree.Branch("BGO_intercept_YZ_err" , fBGO_intercept_YZ_err , "BGO_intercept_YZ_err[2]/D")
    fBGO_lateralE_X                   = array('d', 22*[-999.]);      newtree.Branch("BGO_lateralE_X"       , fBGO_lateralE_X       , "BGO_lateralE_X[22]/D")
    fBGO_lateralE_Y                   = array('d', 22*[-999.]);      newtree.Branch("BGO_lateralE_Y"       , fBGO_lateralE_Y       , "BGO_lateralE_Y[22]/D")
    fBGO_Emax_Bar_Pos                 = array('d',14*[-999.]);      newtree.Branch("BGO_Emax_Bar_Pos",fBGO_Emax_Bar_Pos,"BGO_Emax_Bar_Pos[14]/D")
    fBGO_Rec_STK_Pos                  = array('d',14*[-999.]);      newtree.Branch("BGO_Rec_STK_Pos",fBGO_Rec_STK_Pos,"BGO_Rec_STK_Pos[14]/D")

    ftime                              = array('i', [ 0 ] );         newtree.Branch("time",ftime,"time/I")
    ftimems                            = array('i', [ 0 ] );         newtree.Branch("timems",ftimems,"timems/I")
    flong                              = array('d', [-9999.]);       newtree.Branch("long",flong,"long/D")
    flat                               = array('d', [-9999.]);       newtree.Branch("lat", flat, "lat/D")
    fSTKtrack_to_PSD_topY              = array('d', [-999.] );       newtree.Branch("STKtrack_to_PSD_topY",fSTKtrack_to_PSD_topY,"STKtrack_to_PSD_topY/D")
    fBGOtrack_to_PSD_topY              = array('d', [-999.] );       newtree.Branch("BGOtrack_to_PSD_topY",fBGOtrack_to_PSD_topY,"BGOtrack_to_PSD_topY/D")

    fFit_Xmid           = array('d', [ -999. ] );      newtree.Branch("Fit_Xmid"        ,fFit_Xmid        ,"Fit_Xmid/D")
    fFit_Sigma          = array('d', [ -999. ] );      newtree.Branch("Fit_Sigma"       ,fFit_Sigma       ,"Fit_Sigma/D")
    fFit_Chi2NDF        = array('d', [ -999. ] );      newtree.Branch("Fit_Chi2NDF"     ,fFit_Chi2NDF     ,"Fit_Chi2NDF/D")
    # fFit_ResRel         = array('d', [ -999. ] );      newtree.Branch("Fit_ResRel"      ,fFit_ResRel      ,"Fit_ResRel/D")
    # fFit_ResRel_Layer   = array('d',14* [ -999. ] );   newtree.Branch("Fit_ResRel_Layer",fFit_ResRel_Layer,"Fit_ResRel_Layer[14]/D")

    fFitTail_A           = array('d', [ -999. ] );   newtree.Branch("FitTail_A"      ,fFitTail_A      ,"FitTail_A/D")
    fFitTail_Sigma       = array('d', [ -999. ] );   newtree.Branch("FitTail_Sigma"  ,fFitTail_Sigma  ,"FitTail_Sigma/D")
    fFitTail_bkg         = array('d', [ -999. ] );   newtree.Branch("FitTail_bkg"    ,fFitTail_bkg    ,"FitTail_bkg/D")

    fFitTail_Chi2NDF     = array('d', [ -999. ] );   newtree.Branch("FitTail_Chi2NDF",fFitTail_Chi2NDF,"FitTail_Chi2NDF/D")

    if opts.mc:
        fMC_Xine_Verti  = array('d', [ -999. ] );      newtree.Branch("MC_Xine_Verti",fMC_Xine_Verti,"MC_Xine_Verti/D")
        fMC_Xine_Slant  = array('d', [ -999. ] );      newtree.Branch("MC_Xine_Slant",fMC_Xine_Slant,"MC_Xine_Slant/D")

    BGOz_Top_Edge  = 46.
    BGOz_Bot_Edge  = 448.
    bgo_acceptance_range = 280.
    nEDBINs       = 300;    EDEdge = np.logspace(1,  7, nEDBINs+1)
    nANBINs       = 90;     ANEdge = np.linspace(0., 180., nANBINs+1)
    BGOz_Center   = [58.5,87.5,116.5,145.5,174.5,203.5,232.5,261.5,290.5,319.5,348.5,377.5,406.5,435.5]
    BGOz_Center_X = BGOz_Center[1::2];    BGOz_Center_Y  = BGOz_Center[0::2]   
    PSDz = [-324.7,-310.7,-298.5,-284.5]
    psd_YZ_top = -324.7
    psd_XZ_top = -298.5

    ############# histo defintion #########
    ############# SKIM CHECK      #########
    cut_string                      = ['All', 'etot > 8 GeV ', 'BGO Acceptance', 'EratioLay','BGOLateral','SAA','STK Track','BGO-STK','PSD Fiducial','No PSD Signal']
    h_bgo_projBot_before            = TH2D("h_bgo_projBot_before"           ,"h_bgo_projBot_before;X [mm];Y[mm]",100,-500,500,100,-500,500)
    h_bgo_projBot_after             = TH2D("h_bgo_projBot_after"            ,"h_bgo_projBot_after;X [mm];Y[mm]" ,100,-500,500,100,-500,500)
    h_bgo_projTop_before            = TH2D("h_bgo_projTop_before"           ,"h_bgo_projTop_before;X [mm];Y[mm]",100,-500,500,100,-500,500)
    h_bgo_projTop_after             = TH2D("h_bgo_projTop_after"            ,"h_bgo_projTop_after;X [mm];Y[mm]",100,-500,500,100,-500,500)
    h_bgo_EratioLay_tot_before      = TH1D("h_bgo_EratioLay_tot_before"     ,"h_bgo_EratioLay_tot_before",100,0,1)
    h_bgo_EratioLay_goo_before      = TH1D("h_bgo_EratioLay_goo_before"     ,"h_bgo_EratioLay_goo_before",100,0,1)
    h_bgo_EratioLay_bad_before      = TH1D("h_bgo_EratioLay_bad_before"     ,"h_bgo_EratioLay_bad_before",100,0,1)
    h_bgo_EratioLay_tot_after       = TH1D("h_bgo_EratioLay_tot_after"      ,"h_bgo_EratioLay_tot_after",100,0,1)
    h_bgo_lateralpos_before         = TH1D("h_bgo_lateralpos_before"        ,"h_bgo_lateralpos_before",25,-1.5,23.5)
    h_bgo_lateralpos_after          = TH1D("h_bgo_lateralpos_after"         ,"h_bgo_lateralpos_after" ,25,-1.5,23.5)
    ############# histo defintion #########
    h_stk_clusterX                  = TH1D("h_stk_clusterX"                 ,"h_stk_clusterX;STK Charge [ADC];Counts",1000,0,10000)
    h_stk_clusterY                  = TH1D("h_stk_clusterY"                 ,"h_stk_clusterY;STK Charge [ADC];Counts",1000,0,10000)
    h_psd_chargeX                   = TH1D("h_psd_chargeX"                  ,"h_psd_chargeX;PSD Charge [e];Counts",300,0,30)
    h_psd_chargeY                   = TH1D("h_psd_chargeY"                  ,"h_psd_chargeY;PSD Charge [e];Counts",300,0,30)
    h_psd_chargeX_corr              = TH1D("h_psd_chargeX_corr"             ,"h_psd_chargeX_corr;Corrected PSD X Charge [e];Counts",300,0,30)
    h_psd_chargeY_corr              = TH1D("h_psd_chargeY_corr"             ,"h_psd_chargeY_corr;Corrected PSD Y Charge [e];Counts",300,0,30)
    h_deltaTheta_bgo_stk            = TH1D("h_deltaTheta_bgo_stk"           ,"#Delta#theta (STK - BGO);#Delta#theta [deg];Entries",400,-100,100)
    h_psd_GlobalID                  = TH1D("h_psd_GlobalID"                 ,"h_psd_GlobalID",7000,0,7000)
    h_psd_corr_ID512                = TH2D("h_psd_corr_ID512"               ,"h_psd_corr_ID512",1000,-500,500,200,0,2.)
    h_psd_corr_ID5504               = TH2D("h_psd_corr_ID5504"              ,"h_psd_corr_ID5504",1000,-500,500,200,0,2.)
    h_stk_to_psd                    = TH2D("h_stk_to_psd"                   ,"h_stk_to_psd;X [mm];Y [mm]",100,-1000,1000,100,-1000,1000)
    h_psd_chargeY_before            = TH1D("h_psd_chargeY_before"           ,"h_psd_chargeY;Y Charge [e];Counts",300,0,30)
    h_psd_chargeX_before            = TH1D("h_psd_chargeX_before"           ,"h_psd_chargeX;X Charge [e];Counts",300,0,30)
    h_psd_chargeY_after             = TH1D("h_psd_chargeY_after"            ,"h_psd_chargeY;Y Charge [e];Counts",300,0,30)
    h_psd_chargeX_after             = TH1D("h_psd_chargeX_after"            ,"h_psd_chargeX;X Charge [e];Counts",300,0,30)
    h_energy                        = [TH1D("h_energy_cut_{}".format(i)             ,"h_energy_cut_{}".format(i)               , nEDBINs, EDEdge)                for i in xrange(nselec_cut)]
    h_stk_cluster_XvsY              = [TH2D("h2_stk_cluster_XvsY_plane_{}".format(i),"h2_stk_cluster_XvsY_plane_{}".format(i)  , 100, -500, 500, 100, -500, 500) for i in xrange(nlayer_stk) ]
    h_bgo_ene_lay                   = [TH1D("h_bgo_ene_lay_{}".format(i)            ,"h_bgo_ene_lay_{};Energy BGO [GeV];Counts".format(i), 200, 0, 100)          for i in xrange(nlayer_bgo) ]
    if opts.mc:
        h_mc_stopZ                = TH1D("h_mc_stopZ"               ,"h_mc_stopZ;Stop Z [mm];Counts",500,-500,500)
        h_mc_stopX_vs_Y           = TH2D("h_mc_stopX_vs_Y"          ,"h_mc_stopX_vs_Y;Stop X [mm];Stop Y [mm]",500,-500,500,500,-500,500)
        h_stopZ_good              = TH1D("h_stopZ_good"             ,"h_stopZ_good;Stop Z [mm];Counts",500,-500,500)
        h_stopX_good              = TH1D("h_stopX_good"             ,"h_stopX_good;Stop X [mm];Counts",500,-500,500)
        h_stopY_good              = TH1D("h_stopY_good"             ,"h_stopY_good;Stop Y [mm];Counts",500,-500,500)
        h_bgo_proj_good_Top       = TH2D("h_bgo_proj_good_Top","h_bgo_proj_good_Top;Stop X [mm];Stop Y [mm]",500,-500,500,500,-500,500)
        h_bgo_proj_good_Bot       = TH2D("h_bgo_proj_good_Bot","h_bgo_proj_good_Bot;Stop X [mm];Stop Y [mm]",500,-500,500,500,-500,500)
        h_deltaTheta_mc_bgo       = TH1D("h_deltaTheta_mc_bgo"     ,"#Delta#theta (Truth - BGO);#Delta#theta [deg];Counts",200,-50,50)
        h_deltaTheta_mc_stk       = TH1D("h_deltaTheta_mc_stk"     ,"#Delta#theta (Truth - STK);#Delta#theta [deg];Counts",200,-50,50)
        h_energy_good             = [TH1D("h_energy_good_cut_{}".format(i)        , "After_cut_{};Energy True [GeV];Good Events".format(i), nEDBINs, EDEdge)                       for i in range(nselec_cut)]
        h_energy_bad              = [TH1D("h_energy_bad_cut_{}".format(i)         , "After_cut_{};Energy True [GeV];Bad Events".format(i), nEDBINs, EDEdge)                        for i in range(nselec_cut)]
        h_energy_matrix           = [TH2D("h_energy_matrix_cut_{}".format(i)      , "After_cut_{};Energy True [GeV];Energy BGO [GeV]".format(i), nEDBINs, EDEdge, nEDBINs, EDEdge) for i in range(nselec_cut)]
        h_energy_truth            = [TH1D("h_energy_truth_cut_{}".format(i)       , "After_cut_{};Energy True [GeV];Counts".format(i), nEDBINs, EDEdge)                            for i in range(nselec_cut)]
        h_energy_truth_weight     = [TH1D("h_energy_truth_weight_cut_{}".format(i), "After_cut_{};Energy True [GeV];Counts with weight".format(i), nEDBINs, EDEdge)                for i in range(nselec_cut)]
        h_energy_weight           = [TH1D("h_energy_weight_cut_{}".format(i)      , "After_cut_{};Energy True [GeV];Counts with weight".format(i), nEDBINs, EDEdge)                for i in range(nselec_cut)]
        h_energy_truth_theta      = [TH2D("h_energy_truth_theta_cut_{}".format(i) , "After_cut_{};Energy True [GeV];Theta True [deg]".format(i), nEDBINs, EDEdge, nANBINs, ANEdge) for i in range(nselec_cut)]
        for h in h_energy_truth_weight + h_energy_weight:  h.Sumw2()
    if opts.data: 
        h_terrestrial_lat_vs_long =  TH2D("h_terrestrial_lat_vs_long","h_terrestrial_lat_vs_long",360,0,360,180,-90,90)

    ###########################################################################
    ######################### READ TREE ADDRESS         #######################
    ###########################################################################
    dmpch = DmpChain("CollectionTree")
    metach = TChain("RunMetadataTree")
    files = [f.replace("\n","") for f in open(inputfile,'r').readlines()]
    for ifile, f in enumerate(files):
        DMPSW.IOSvc.Set("InData/Read" if ifile == 0 else "InData/ReadMore",f)
        if True:#isfile(f):
            dmpch.Add(f)
            metach.Add(f)
            print ifile , f
        else:
            with open(oout_text_miss,'ar') as file:
                file.write(f+'\n')
                continue
    if opts.data:
        DMPSW.IOSvc.Set("OutData/NoOutput", "True")
        DMPSW.IOSvc.Initialize()
        pFilter = DmpFilterOrbit("EventHeader")
        pFilter.ActiveMe()
    runmetadata = DmpRunMetadata()                          # [optional] - only if you use STK and run on the data (needed for the alignment)
    metach.SetBranchAddress("RunMetadata", runmetadata)     # [optional]   ......
    has_quenching = False
    if opts.mc:
        has_quenching = any(branch.GetName() == "DmpEvtBgoQuenchRec" for branch in dmpch.GetListOfBranches())
        print "BGO Quenching: ON" if has_quenching else "BGO Quenching: OFF"
    #####################################################################
    ######################## START ENTRY LOOP ###########################
    #####################################################################
    nevents = dmpch.GetEntries()
    print ' Number of events: ',nevents
    ntrack_newsel = 0
    dmpch.SetOutputDir(root_dir,stream_name)
    if opts.skim: print 'skim option activeted'
    # PeVSpace DAMPE Api Setup
    wrong_id = 0
    for iev in xrange(0,nevents):
        if(iev % 10000 == 0): print 'Processing event: ',iev
        if opts.mc:           DmpVSvc.gPsdECor.SetMCflag(1)
        pev=dmpch.GetDmpEvent(iev);    metach.GetEntry(iev);         good_event = False
        stopZ_parent  = -1000;         startX_parent = -1000
        stopX_parent  = -1000;         startY_parent = -1000
        stopY_parent  = -1000;         startZ_parent = -1000
        n_Secondaries = 0
        bgorec       = pev.pEvtBgoRec()
        bgoquenchrec = pev.pEvtBgoQuenchRec()
        stkclusters  = pev.GetStkSiClusterCollection()
        stkladders   = pev.GetStkLadderAdcCollection()
        is_first_event = (iev == 0)
        if opts.mc:
            if is_first_event:   pevspace_api.Initialize(False, bgorec, stkclusters, stkladders, config="ions");       bgo_api.Initialize(bgorec); bgo_api_quench.Initialize(bgoquenchrec)
            else:                pevspace_api.Rebind(bgorec, stkclusters, stkladders);                                 bgo_api.BindBgoRec(bgorec); bgo_api_quench.BindBgoRec(bgoquenchrec)
        if opts.data:          
            if is_first_event:   pevspace_api.Initialize(True, bgorec, stkclusters, None, runmetadata, config="ions"); bgo_api.Initialize(bgorec)
            else:                pevspace_api.Rebind(bgorec, stkclusters, 0, runmetadata);                             bgo_api.BindBgoRec(bgorec)
        
        pevspace_api.Predict(bgodirection=True, stkvertex=True, stktrack=True)
        pevspace_api.ObtainTrackHits()

        etot_truth    = -9.
        theta_truth   = -9.
        phi_truth     = -9.
        stopVol_index = -9

        if opts.mc:
            # fMC_Sec_E.clear() # fMC_Sec_q.clear()
            parent_particleID = int(pev.pEvtSimuPrimaries().pvpart_pdg)
            etot_truth = pev.pEvtSimuPrimaries().pvpart_ekin/1000. 
            px = pev.pEvtSimuPrimaries().pvpart_px
            py = pev.pEvtSimuPrimaries().pvpart_py
            pz = pev.pEvtSimuPrimaries().pvpart_pz
            theta_truth = math.atan2(math.hypot(px, py), pz) * 180.0 / math.pi
            phi_truth   = math.atan2(py, px) * 180.0 / math.pi
            if(int(parent_particleID) != mc_pdg_particle_id): print "*************WRONG PARTICLE ID, particle ID ", pev.pEvtSimuPrimaries().pvpart_pdg; wrong_id += 1; continue
            if(pev.pSimuTrajectory(0).parentID == 0):
                stopZ_parent  = pev.pSimuTrajectory(0).stop_z;    startX_parent = pev.pSimuTrajectory(0).start_x
                stopX_parent  = pev.pSimuTrajectory(0).stop_x;    startY_parent = pev.pSimuTrajectory(0).start_y
                stopY_parent  = pev.pSimuTrajectory(0).stop_y;    startZ_parent = pev.pSimuTrajectory(0).start_z
                stopVol_index = pev.pSimuTrajectory(0).stop_index
                # print "Stop Index={} ( -1=unkown (could be PSD), 1=BGO, =second 2mm W (closest to BGO), 3=first 2mm W, 4=1mm W, 5=SSD )".format(stopVol_index)
            else:
                print " ERROR NO PARENT!!! "
                print " The corrupted event is in this file: "
                print dmpch.GetFile().GetName()
                print " Continue skim anyways.. (trial)"
                break

            secondary_maxE    = -1.
            secondary_maxE_id = -1
            for it in xrange(0, pev.NSimuTrajectory()):
                if (pev.pSimuTrajectory(it).parentID != 0):
                    n_Secondaries += 1
                    seconaries_E  = pev.pSimuTrajectory(it).ekin/1000. # GeV
                    seconaries_id = it
                    # Add part
                    if (seconaries_E > secondary_maxE ):
                        secondary_maxE    = seconaries_E
                        secondary_maxE_id = it
            if(secondary_maxE>0 and it>= 0 and pev.pSimuTrajectory(secondary_maxE_id).parentID == 1 and mc_pdg_particle_id == pev.pSimuTrajectory(secondary_maxE_id).pdg_id):
                fMC_Sec_E[0]= secondary_maxE
            else:
                fMC_Sec_E[0] = 0

            #         fMC_Sec_E.push_back(pev.pSimuTrajectory(it).ekin/1000.)
            #         fMC_Sec_q.push_back(pev.pSimuTrajectory(it).charge)
            #         print "secondries charge {}, ekin {}".format(pev.pSimuTrajectory(it).charge, pev.pSimuTrajectory(it).ekin)    
            # print ("n_Secondaries from primary = ", n_Secondaries)
            # print ("Filled MC truth start-stop vectors, N = ", pev.NSimuTrajectory())
            h_mc_stopX_vs_Y.Fill(stopX_parent,stopY_parent)
            h_mc_stopZ.Fill(stopZ_parent)
            def_good_truth_stopXY = False
            def_good_truth_stopZ  = (stopZ_parent <= 350. and stopZ_parent >= -280.)
            if(stopZ_parent  < 0.):  def_good_truth_stopXY = abs(stopX_parent) < 400. and abs(stopY_parent )< 400.
            else:                    def_good_truth_stopXY = abs(stopX_parent) < 300. and abs(stopY_parent )< 300.
            interceptXZ_truth = ((startZ_parent*stopX_parent) - (stopZ_parent*startX_parent) )/(startZ_parent-stopZ_parent); slope_X = (  startX_parent - stopX_parent)/(  startZ_parent - stopZ_parent); 
            interceptYZ_truth = ((startZ_parent*stopY_parent) - (stopZ_parent*startY_parent) )/(startZ_parent-stopZ_parent); slope_Y = (  startY_parent - stopY_parent)/(  startZ_parent - stopZ_parent); 
            x_proj_truth_BGOTop = interceptXZ_truth  + BGOz_Top_Edge * slope_X; x_proj_truth_BGOBot = interceptXZ_truth  + BGOz_Bot_Edge * slope_X 
            y_proj_truth_BGOTop = interceptYZ_truth  + BGOz_Top_Edge * slope_Y; y_proj_truth_BGOBot = interceptYZ_truth  + BGOz_Bot_Edge * slope_Y 
            
            def_good_truth_bgoAcc = abs(x_proj_truth_BGOTop) < bgo_acceptance_range and  abs(y_proj_truth_BGOTop) < bgo_acceptance_range and abs(x_proj_truth_BGOBot) < bgo_acceptance_range and  abs(y_proj_truth_BGOBot) < bgo_acceptance_range
            if(def_good_truth_stopXY==True and def_good_truth_stopZ == True and def_good_truth_bgoAcc == True):
                good_event = True
                h_stopZ_good.Fill(stopZ_parent); h_stopX_good.Fill(stopX_parent); h_stopY_good.Fill(stopY_parent)
                h_bgo_proj_good_Top.Fill(x_proj_truth_BGOTop,y_proj_truth_BGOTop)
                h_bgo_proj_good_Bot.Fill(x_proj_truth_BGOBot,y_proj_truth_BGOBot)
                if(abs(stopX_parent) > 400. or abs(stopY_parent) > 400.): print iev, stopX_parent, stopY_parent

        #Energy corrections for Saturation and Quenching       
        etot                  = bgorec.GetTotalEnergy()/1000. 
        etot_SatCorr          = [bgorec.GetDy2SatEcor(1)/1000., bgorec.GetDy2SatEcor(2)/1000.]
        etot_MLSatCorr        = [bgorec.GetDy2SatEcor(1)/1000., bgorec.GetDy2SatEcor(2)/1000.]
        etot_quench           = -999.
        etot_SatCorr_Quench   = [-999., -999.]
        etot_MLSatCorr_Quench = [-999., -999.]
        if opts.mc:
            if has_quenching:
                try:
                    etot_quench               = bgoquenchrec.GetTotalEnergy()/1000.
                    etot_SatCorr_Quench       = [bgoquenchrec.GetDy2SatEcor(1)/1000. , bgoquenchrec.GetDy2SatEcor(2)/1000.]
                    etot_MLSatCorr_Quench     = [bgoquenchrec.GetDy2SatEcor(1)/1000. , bgoquenchrec.GetDy2SatEcor(2)/1000.]
                    if etot_quench > 1e3:
                        bgo_api_quench.Predict(1, method = "ions")
                        if bgo_api_quench.IsSaturated():
                            bgo_api_quench.Predict(1, method = "ions");    etot_MLSatCorr_Quench[0]  = bgo_api_quench.GetReconstructedBGOE()/1000.
                            bgo_api_quench.Predict(2, method = "ions");    etot_MLSatCorr_Quench[1]  = bgo_api_quench.GetReconstructedBGOE()/1000.
                    etot_MLSatCorr[0] = etot_MLSatCorr_Quench[0]
                    etot_MLSatCorr[1] = etot_MLSatCorr_Quench[1]
                except Exception as e:
                    print("[WARN] Quenching correction failed at Event:", iev, ":", e)
            else:
                etot_SatCorr_Quench      = [bgorec.GetDy2SatEcor(1)/1000., bgorec.GetDy2SatEcor(2)/1000.]
                etot_MLSatCorr_Quench    = [bgorec.GetDy2SatEcor(1)/1000., bgorec.GetDy2SatEcor(2)/1000.]
                if etot > 1e3:
                    bgo_api.Predict(1, method = "ions")
                    if bgo_api.IsSaturated():
                        bgo_api.Predict(1, method = "ions");    etot_MLSatCorr_Quench[0]  = bgo_api.GetReconstructedBGOE()/1000.
                        bgo_api.Predict(2, method = "ions");    etot_MLSatCorr_Quench[1]  = bgo_api.GetReconstructedBGOE()/1000.
                etot_MLSatCorr[0] = etot_MLSatCorr_Quench[0]
                etot_MLSatCorr[1] = etot_MLSatCorr_Quench[1]
        else: # opts.data
            if etot > 1e3:
                bgo_api.Predict(1, method = "ions")
                if bgo_api.IsSaturated():
                    bgo_api.Predict(1, method = "ions");    etot_MLSatCorr[0]  = bgo_api.GetReconstructedBGOE()/1000.
                    bgo_api.Predict(2, method = "ions");    etot_MLSatCorr[1]  = bgo_api.GetReconstructedBGOE()/1000.

        # print "Filled Energy BGO"
        ##################################
        ##################################
        ##################################
        h_energy[0].Fill(etot)
        if opts.mc: fill_mc_histos(0, etot, etot_truth, theta_truth, 2.6, good_event, h_energy_truth, h_energy_matrix, h_energy_weight, h_energy_truth_weight, h_energy_truth_theta, h_energy_good, h_energy_bad) 
        ####### Cut1: BGO Energy > E_min #######################
        if(etot < e_min): continue
        h_energy[1].Fill(etot)
        if opts.mc: fill_mc_histos(1, etot, etot_truth, theta_truth, 2.6, good_event, h_energy_truth, h_energy_matrix, h_energy_weight, h_energy_truth_weight, h_energy_truth_theta, h_energy_good, h_energy_bad) 
        ###### Cut2 & 3: BGO Reconstruction && BGO acceptance at the last layer of the BGO  #######################
        x_proj_rec_BGOBot =  pevspace_api.GetDirectionBGOInteceptX() + BGOz_Bot_Edge  * pevspace_api.GetDirectionBGOSlopeX()
        y_proj_rec_BGOBot =  pevspace_api.GetDirectionBGOInteceptY() + BGOz_Bot_Edge  * pevspace_api.GetDirectionBGOSlopeY()
        x_proj_rec_BGOTop =  pevspace_api.GetDirectionBGOInteceptX() + BGOz_Top_Edge  * pevspace_api.GetDirectionBGOSlopeX()
        y_proj_rec_BGOTop =  pevspace_api.GetDirectionBGOInteceptY() + BGOz_Top_Edge  * pevspace_api.GetDirectionBGOSlopeY()
        h_bgo_projBot_before.Fill(x_proj_rec_BGOBot,y_proj_rec_BGOBot)
        h_bgo_projTop_before.Fill(x_proj_rec_BGOTop,y_proj_rec_BGOTop)
        bgo_acceptance = abs(x_proj_rec_BGOBot) < bgo_acceptance_range and abs(y_proj_rec_BGOBot) < bgo_acceptance_range and abs(x_proj_rec_BGOTop) < bgo_acceptance_range and abs(y_proj_rec_BGOTop) < bgo_acceptance_range
        if( ( pevspace_api.GetDirectionBGOSlopeX() == 0 and pevspace_api.GetDirectionBGOInteceptX() == 0 ) or ( pevspace_api.GetDirectionBGOSlopeY() == 0  and pevspace_api.GetDirectionBGOInteceptY() == 0 ) ): continue

        if not (bgo_acceptance): continue
        h_energy[2].Fill(etot)
        if opts.mc: fill_mc_histos(2, etot, etot_truth, theta_truth, 2.6, good_event, h_energy_truth, h_energy_matrix, h_energy_weight, h_energy_truth_weight, h_energy_truth_theta, h_energy_good, h_energy_bad) 
        h_bgo_projBot_after.Fill(x_proj_rec_BGOBot,y_proj_rec_BGOBot)
        h_bgo_projTop_after.Fill(x_proj_rec_BGOTop,y_proj_rec_BGOTop)
        ######## Cut4: MaxEneLay Events with more than 35% of their energy deposited in one single layer of BGO (side-entering events) are rejected#########
        BGO_LayerEnergy = np.array([bgorec.GetELayer(ibgo) for ibgo in range(nlayer_bgo)])
        Efrac_max       = np.max(BGO_LayerEnergy)/1000./etot
        h_bgo_EratioLay_tot_before.Fill(Efrac_max)
        if(good_event == True): h_bgo_EratioLay_goo_before.Fill(Efrac_max)
        else:                   h_bgo_EratioLay_bad_before.Fill(Efrac_max)
        if(Efrac_max > 0.35):   continue      
        h_bgo_EratioLay_tot_after.Fill(Efrac_max)
        h_energy[3].Fill(etot)
        if opts.mc: fill_mc_histos(3, etot, etot_truth, theta_truth, 2.6, good_event, h_energy_truth, h_energy_matrix, h_energy_weight, h_energy_truth_weight, h_energy_truth_theta, h_energy_good, h_energy_bad) 
        ######### Cut5 : BGO Lateral Cut Events where the maximum energy deposited in layers 1-2-3 (layer numbering starts at 0) is at the edge of the calorimeter (bars 0 and 21) are rejected
        pos_max_lateral = False
        lateral_pos_vec = []
        for ilay in xrange(1,4):
            BGO_BarEnergy       = np.array([bgorec.GetEdepPos(ilay,ibar) for ibar in xrange(22)])
            lateral_pos         = np.argmax(BGO_BarEnergy);        ene_lay          = np.max(BGO_BarEnergy)
            if(ene_lay <= 0.): lateral_pos = -1
            h_bgo_lateralpos_before.Fill(lateral_pos)
            lateral_pos_vec.append(lateral_pos)
        ############# Test Xin method #######
        barNumberMaxEBarLayer = []
        MaxEBarLayer = []
        for ia in xrange(0,3):
            barNumberMaxEBarLayer.append(-1)
            MaxEBarLayer.append(0)
        for ihit in xrange(0,pev.NEvtBgoHits()):
            hitE = pev.pEvtBgoHits().fEnergy[ihit]
            layID = pev.pEvtBgoHits().GetLayerID(ihit)
            if(layID == 1 or layID == 2 or layID ==3):
                if(hitE > MaxEBarLayer[layID -1]):
                    barNumberMaxEBarLayer[layID -1] = (pev.pEvtBgoHits().fGlobalBarID[ihit] >> 6) & 0x1f
                    MaxEBarLayer[layID -1] = hitE
        for jj in xrange(0,len(barNumberMaxEBarLayer)):
            if(barNumberMaxEBarLayer[jj] <= 0 or barNumberMaxEBarLayer[jj] == 21):
                pos_max_lateral = True 
        if(pos_max_lateral == True): continue
        for ilay in xrange(0,3): h_bgo_lateralpos_after.Fill(lateral_pos_vec[ilay])
        h_energy[4].Fill(etot)
        if opts.mc: fill_mc_histos(4, etot, etot_truth, theta_truth, 2.6, good_event, h_energy_truth, h_energy_matrix, h_energy_weight, h_energy_truth_weight, h_energy_truth_theta, h_energy_good, h_energy_bad) 
        if opts.skim: dmpch.SaveCurrentEvent(stream_name)
        ################################################################################
        ####################### AS SKIMMED FILES UP TO HERE ############################
        ################################################################################
        ############# Cut6 : Reject SAA Region, SAA only for data ######################
        if opts.data:
            longitude = pev.pEvtAttitude().lon_geo
            latitude  = pev.pEvtAttitude().lat_geo
        else:
            longitude = 0
            latitude  = 0
        h_energy[5].Fill(etot)
        if opts.data:
            inSAA = pFilter.IsInSAA(pev.pEvtHeader().GetSecond())
            if (inSAA): continue 
            h_terrestrial_lat_vs_long.Fill(longitude,latitude)
        else: fill_mc_histos(5, etot, etot_truth, theta_truth, 2.6, good_event, h_energy_truth, h_energy_matrix, h_energy_weight, h_energy_truth_weight, h_energy_truth_theta, h_energy_good, h_energy_bad) 
        ############# Cut7 & 8: Get STK Track and BGO Track######################
        fSTK_vertexPrediction[0] = pevspace_api.GetVertexPrediction()
        phi_bgo   = np.arctan2(pevspace_api.GetDirectionBGOSlopeY(), pevspace_api.GetDirectionBGOSlopeX())
        theta_bgo = np.arctan(np.sqrt(pevspace_api.GetDirectionBGOSlopeX()**2 + pevspace_api.GetDirectionBGOSlopeY()**2)); theta_bgo_deg = theta_bgo*180/np.pi 
        theta_stk = np.arctan(np.sqrt(pevspace_api.GetDirectionSTKSlopeX()**2 + pevspace_api.GetDirectionSTKSlopeY()**2)); theta_stk_deg = theta_stk*180/np.pi 
        hitClusterSum        = [0,0]
        hitADCetaCorrSum     = [0,0]
        ConvertSTKCharge     = [0,0]
        ConvertSTKCharge_avg = 0
        etaCorr = DmpStkClusterEtaCorrection()
        cluster_X_adc =  array('d', 6*[ -999.] ); cluster_X_adc_etacorr =  array('d', 6*[ -999.] ); cluster_X_position =  array('d', 6*[ -999.] )
        cluster_Y_adc =  array('d', 6*[ -999.] ); cluster_Y_adc_etacorr =  array('d', 6*[ -999.] ); cluster_Y_position =  array('d', 6*[ -999.] )
        for j in range(12):
            hitclustersignal = pevspace_api.GetTrackHitSignal(j)
            hitclusterid     = pevspace_api.GetTrackHitID(j)     # ID of hit cluster in the [stkclusters] collection
            if hitclusterid >= 0:                                #  - cluster/hit for this layer
                hitClusterSum[j%2] += 1
                cluster = stkclusters.ConstructedAt(hitclusterid)
                if(j%2 == 0):
                    cluster_X_adc[j//2]         = hitclustersignal
                    cluster_X_adc_etacorr[j//2] = etaCorr.getStkEtaCorrEnergy(cluster, np.cos(theta_stk))*np.cos(theta_stk)
                    cluster_X_position[j//2]      = cluster.GetX()
                    hitADCetaCorrSum[j%2]        += etaCorr.getStkEtaCorrEnergy(cluster, np.cos(theta_stk))*np.cos(theta_stk)
                elif(j%2 == 1):
                    cluster_Y_adc[j//2]         = hitclustersignal
                    cluster_Y_adc_etacorr[j//2] = etaCorr.getStkEtaCorrEnergy(cluster, np.cos(theta_stk))*np.cos(theta_stk)
                    cluster_Y_position[j//2]      = cluster.GetY()
                    hitADCetaCorrSum[j%2]        += etaCorr.getStkEtaCorrEnergy(cluster, np.cos(theta_stk))*np.cos(theta_stk)

        if (hitClusterSum[0] > 0):
            ConvertSTKCharge[0] = math.sqrt(hitADCetaCorrSum[0]/52./hitClusterSum[0])
            # print "X plane total clusters={}, toal ADC etaCor={}, Calculated STK Charge={}".format(hitClusterSum[0],hitADCetaCorrSum[0],ConvertSTKCharge[0])
        if (hitClusterSum[1] > 0):
            ConvertSTKCharge[1] = math.sqrt(hitADCetaCorrSum[1]/52./hitClusterSum[1])
            # print "Y plane total clusters={}, toal ADC etaCor={}, Calculated STK Charge={}".format(hitClusterSum[1],hitADCetaCorrSum[1],ConvertSTKCharge[1])
        if (hitClusterSum[0] > 0 or hitClusterSum[1] > 0):
            ConvertSTKCharge_avg = math.sqrt((hitADCetaCorrSum[0]+hitADCetaCorrSum[1])/52./(hitClusterSum[0]+hitClusterSum[1]))
            # print "total clusters={}, toal ADC etaCor={}, Calculated STK Charge={}".format(hitClusterSum[1]+hitClusterSum[0],hitADCetaCorrSum[1]+hitADCetaCorrSum[0],ConvertSTKCharge_avg)

        fSTK_X_Charge_etaCorr[0]     = ConvertSTKCharge[0]
        fSTK_Y_Charge_etaCorr[0]     = ConvertSTKCharge[1]
        fSTK_Charge_etaCorr_avg[0]   = ConvertSTKCharge_avg

        deltaTheta_rec_sel = theta_bgo_deg - theta_stk_deg
        h_deltaTheta_bgo_stk.Fill(deltaTheta_rec_sel)
        if opts.mc:
            delta_theta_bgo = theta_truth - theta_bgo; h_deltaTheta_mc_bgo.Fill(delta_theta_bgo)
            delta_theta_stk = theta_truth - theta_stk; h_deltaTheta_mc_stk.Fill(delta_theta_stk)
        
        # Cut 7: No good STK tracks found
        if ( hitClusterSum[0] == 0 or hitClusterSum[1] == 0): continue
        h_energy[6].Fill(etot)
        if opts.mc: fill_mc_histos(6, etot, etot_truth, theta_truth, 2.6, good_event, h_energy_truth, h_energy_matrix, h_energy_weight, h_energy_truth_weight, h_energy_truth_theta, h_energy_good, h_energy_bad) 
        # Cut 8: Large diffence between STK Track and BGO Track 
        if abs(theta_bgo_deg - theta_stk_deg) > delta_theta_max: continue
        h_energy[7].Fill(etot)
        if opts.mc: fill_mc_histos(7, etot, etot_truth, theta_truth, 2.6, good_event, h_energy_truth, h_energy_matrix, h_energy_weight, h_energy_truth_weight, h_energy_truth_theta, h_energy_good, h_energy_bad) 
        h_stk_clusterX.Fill(cluster_X_adc[0]);                     h_stk_clusterY.Fill(cluster_Y_adc[0])
        for iplane in xrange(nlayer_stk):  h_stk_cluster_XvsY[iplane].Fill(cluster_X_position[iplane], cluster_Y_position[iplane])
        
        ########## Cut 9: PSD FIDUCIAL VOLUME CUT. events interacting with the PSD should reside within 400 mm (in both X and Y views) from its center, thus ensuring a well contained event. ###############
        track_slope        = TVector3(pevspace_api.GetDirectionSTKSlopeX(), pevspace_api.GetDirectionSTKSlopeY(), 1)
        track_impact_point = TVector3(pevspace_api.GetTrackHitImpactX(), pevspace_api.GetTrackHitImpactY(), pevspace_api.GetTrackHitImpactZ())
        stk_to_psd_topY = (track_slope.Y()*(psd_YZ_top - track_impact_point.Z()) + track_impact_point.Y())
        stk_to_psd_topX = (track_slope.X()*(psd_XZ_top - track_impact_point.Z()) + track_impact_point.X())
        h_stk_to_psd.Fill(stk_to_psd_topX,stk_to_psd_topY)
        if(abs(stk_to_psd_topX) > 400.): continue
        if(abs(stk_to_psd_topY) > 400.): continue
        fSTKtrack_to_PSD_topY[0] = stk_to_psd_topY
        h_energy[8].Fill(etot)
        if opts.mc: fill_mc_histos(8, etot, etot_truth, theta_truth, 2.6, good_event, h_energy_truth, h_energy_matrix, h_energy_weight, h_energy_truth_weight, h_energy_truth_theta, h_energy_good, h_energy_bad) 

        ######### STK - PSD MATCH #############
        # Match the hits from PSD and tracks from STK proj, and recorded as X or Y axis or 0 / 1 Layer for the Charged Correction
        # PSD Charge X and Y  
        psd_vec_X_E          = [[]for _ in range(2)];       psd_vec_Y_E          = [[]for _ in range(2)]
        psd_vec_X_ES0        = [[]for _ in range(2)];       psd_vec_Y_ES0        = [[]for _ in range(2)]
        psd_vec_X_ES1        = [[]for _ in range(2)];       psd_vec_Y_ES1        = [[]for _ in range(2)]
        psd_vec_X_gid        = [[]for _ in range(2)];       psd_vec_Y_gid        = [[]for _ in range(2)]
        psd_vec_X_pathlength = [[]for _ in range(2)];       psd_vec_Y_pathlength = [[]for _ in range(2)]
        psd_vec_X_pos        = [[]for _ in range(2)];       psd_vec_Y_pos        = [[]for _ in range(2)]
        psd_vec_X_bid        = [[]for _ in range(2)];       psd_vec_Y_bid        = [[]for _ in range(2)]
        for ipsd in xrange(0,pev.NEvtPsdHits()):
            if(pev.pEvtPsdHits().IsHitMeasuringX(ipsd)):
                crossingX = False;        lengthX = [-99999.,-99999.];              array_lengthX = array('d',lengthX)
                if(pev.pEvtPsdHits().GetHitZ(ipsd) < -298.49 and pev.pEvtPsdHits().GetHitZ(ipsd) > -298.51): npsdX = 0
                if(pev.pEvtPsdHits().GetHitZ(ipsd) < -284.49 and pev.pEvtPsdHits().GetHitZ(ipsd) > -284.51): npsdX = 1
                if opts.mc:               crossingX = DmpVSvc.gPsdECor.GetPathLPMC(pev.pEvtPsdHits().fGlobalBarID[ipsd],track_slope, track_impact_point, array_lengthX)
                else:                     crossingX = DmpVSvc.gPsdECor.GetPathLengthPosition(pev.pEvtPsdHits().fGlobalBarID[ipsd],track_slope,track_impact_point, array_lengthX)
                if(crossingX == True):
                    psd_vec_X_E[npsdX].append(pev.pEvtPsdHits().fEnergy[ipsd]) 
                    psd_vec_X_ES0[npsdX].append(pev.pEvtPsdHits().fES0[ipsd]) 
                    psd_vec_X_ES1[npsdX].append(pev.pEvtPsdHits().fES1[ipsd])
                    psd_vec_X_gid[npsdX].append(pev.pEvtPsdHits().fGlobalBarID[ipsd]) 
                    psd_vec_X_bid[npsdX].append(pev.pEvtPsdHits().GetHittedBarNumber()) 
                    psd_vec_X_pathlength[npsdX].append(array_lengthX[1]) 
                    psd_vec_X_pos[npsdX].append(pev.pEvtPsdHits().GetHitX(ipsd))
                    # if(npsdX == 0 ): print "X layID = {}, barID = {} , x = {}, y = {}, z={} ".format( npsdX, pev.pEvtPsdHits().GetHittedBarNumber(), pev.pEvtPsdHits().GetHitX(ipsd), pev.pEvtPsdHits().GetHitY(ipsd), pev.pEvtPsdHits().GetHitZ(ipsd) )

            elif(pev.pEvtPsdHits().IsHitMeasuringY(ipsd)):
                crossingY = False;         lengthY = [-99999.,-99999.];             array_lengthY = array('d',lengthY)
                if(pev.pEvtPsdHits().GetHitZ(ipsd) < -324.69 and pev.pEvtPsdHits().GetHitZ(ipsd) > -324.71): npsdY = 0 
                if(pev.pEvtPsdHits().GetHitZ(ipsd) < -310.69 and pev.pEvtPsdHits().GetHitZ(ipsd) > -310.71): npsdY = 1
                if opts.mc: crossingY = DmpVSvc.gPsdECor.GetPathLPMC(pev.pEvtPsdHits().fGlobalBarID[ipsd], track_slope, track_impact_point, array_lengthY)
                else:       crossingY = DmpVSvc.gPsdECor.GetPathLengthPosition(pev.pEvtPsdHits().fGlobalBarID[ipsd],track_slope, track_impact_point, array_lengthY)
                if (crossingY == True):
                    psd_vec_Y_E[npsdY].append(pev.pEvtPsdHits().fEnergy[ipsd]) 
                    psd_vec_Y_ES0[npsdY].append(pev.pEvtPsdHits().fES0[ipsd])
                    psd_vec_Y_ES1[npsdY].append(pev.pEvtPsdHits().fES1[ipsd])
                    psd_vec_Y_gid[npsdY].append(pev.pEvtPsdHits().fGlobalBarID[ipsd]) 
                    psd_vec_Y_bid[npsdY].append(pev.pEvtPsdHits().GetHittedBarNumber()) 
                    psd_vec_Y_pathlength[npsdY].append(array_lengthY[1]) 
                    psd_vec_Y_pos[npsdY].append(pev.pEvtPsdHits().GetHitY(ipsd))
                    # print "Y layID = {}, barID = {} , x = {}, y = {}, z={} ".format( npsdY, pev.pEvtPsdHits().GetHittedBarNumber(), pev.pEvtPsdHits().GetHitX(ipsd), pev.pEvtPsdHits().GetHitY(ipsd), pev.pEvtPsdHits().GetHitZ(ipsd) )

        check_psd = False
        for ipsd in xrange(0,2):
            if(len(psd_vec_Y_E[ipsd])>1 or len(psd_vec_X_E[ipsd])>1) :
                check_psd = True
        if(check_psd == True):
            print '******* ERROR!!!!!!!!!!!!! *****'
            print 'Event with more than 1 psd bar per layer', iev
            print psd_vec_X_E, psd_vec_Y_E
            print psd_vec_X_pathlength, psd_vec_Y_pathlength
            print psd_vec_X_pos, psd_vec_Y_pos
        PSD_X_Energy        = [-999.,-999.];  psdvec            = []
        PSD_Y_Energy        = [-999.,-999.];  psdvec_pathlength = []
        PSD_X_Energy_corr   = [-999.,-999.];  PSD_X_HitTrackY   = [-999.,-999.]
        PSD_X_ES0_corr      = [-999.,-999.];  PSD_Y_HitTrackX   = [-999.,-999.]
        PSD_X_ES1_corr      = [-999.,-999.];  PSD_X_pathlength  = [-999.,-999.]
        PSD_X_ES0ES1_corr   = [-999.,-999.];  PSD_Y_pathlength  = [-999.,-999.]
        PSD_Y_Energy_corr   = [-999.,-999.];  PSD_X_CenterPos   = [-999.,-999.]
        PSD_Y_ES0_corr      = [-999.,-999.];  PSD_Y_CenterPos   = [-999.,-999.]
        PSD_Y_ES1_corr      = [-999.,-999.];  PsdEC_tmpX        = 0.
        PSD_Y_ES0ES1_corr   = [-999.,-999.];  PsdEC_tmpY        = 0.

        for ipsd in xrange(0,2): # Search 2 Layer of PSD at same axis (ipsd = 0,1)
            if(len(psd_vec_Y_E[ipsd]) > 0):                 # Y-axis if get Hit Lenght > 0  find max length of PSD bar
                pos_max_len = np.argmax(psd_vec_Y_pathlength[ipsd]);  lengthY = [-99999.,-99999.];   array_lengthY = array('d',lengthY); test_pos = False ;    PsdEC_tmpY = -1.
                if opts.mc:  test_pos = DmpVSvc.gPsdECor.GetPathLPMC(psd_vec_Y_gid[ipsd][pos_max_len], track_slope, track_impact_point, array_lengthY)
                else:        test_pos = DmpVSvc.gPsdECor.GetPathLengthPosition(psd_vec_Y_gid[ipsd][pos_max_len], track_slope, track_impact_point, array_lengthY)
                if(test_pos == True): PsdEC_tmpY = DmpVSvc.gPsdECor.GetPsdECor(psd_vec_Y_gid[ipsd][pos_max_len], array_lengthY[0]/10.)
                else:                 print "****** ERROR! it should be true!!!"
                AttCorY0                = DmpVSvc.gPsdECor.GetPsdMipAttESp3(psd_vec_Y_gid[ipsd][pos_max_len], 0, array_lengthY[0])    
                AttCorY1                = DmpVSvc.gPsdECor.GetPsdMipAttESp3(psd_vec_Y_gid[ipsd][pos_max_len], 1, array_lengthY[0])
                lay                     = DmpPsdBase.GetLayerID(psd_vec_Y_gid[ipsd][pos_max_len])
                bar                     = DmpPsdBase.GetStripID(psd_vec_Y_gid[ipsd][pos_max_len])                                                              
                PSD_Y_Energy[ipsd]      = psd_vec_Y_E[ipsd][pos_max_len]
                PSD_Y_Energy_corr[ipsd] = psd_vec_Y_E[ipsd][pos_max_len]*PsdEC_tmpY
                if(len(psd_vec_Y_ES0[ipsd]) > 0):
                    PSD_Y_ES0_corr[ipsd] = np.sqrt(psd_vec_Y_ES0[ipsd][pos_max_len]/AttCorY0*10./array_lengthY[1]) #Charge After Attenuation Correction
                    if opts.data: PSD_Y_ES0_corr[ipsd] = DmpVSvc.gPsdECor.GetQuenchEqalCalFunTwoEnd(lay, bar, 0, PSD_Y_ES0_corr[ipsd]) #Quenching & Equalization Correction (only for FD)
                else: PSD_Y_ES0_corr[ipsd] = -1.
                if(len(psd_vec_Y_ES1[ipsd]) > 0):
                    PSD_Y_ES1_corr[ipsd] = np.sqrt(psd_vec_Y_ES1[ipsd][pos_max_len]/AttCorY1*10./array_lengthY[1])
                    if opts.data:  PSD_Y_ES1_corr[ipsd] = DmpVSvc.gPsdECor.GetQuenchEqalCalFunTwoEnd(lay, bar, 1, PSD_Y_ES1_corr[ipsd])
                else: PSD_Y_ES1_corr[ipsd] = -1.
                PSD_Y_ES0ES1_corr[ipsd] = (PSD_Y_ES0_corr[ipsd] + PSD_Y_ES1_corr[ipsd])/2.0
                #Position Correction (only for FD)
                if opts.data: PSD_Y_ES0ES1_corr[ipsd] = DmpVSvc.gPsdECor.GetPosCorrectedCharge(lay, bar, array_lengthY[0], PSD_Y_ES0ES1_corr[ipsd])
                PSD_Y_HitTrackX[ipsd]        = array_lengthY[0]
                PSD_Y_pathlength[ipsd]    = array_lengthY[1]
                PSD_Y_CenterPos[ipsd]     = psd_vec_Y_pos[ipsd][pos_max_len]
                h_psd_GlobalID.Fill(psd_vec_Y_gid[ipsd][pos_max_len])
                if(PSD_Y_Energy[ipsd] > 0.):                                                 h_psd_chargeY.Fill(np.sqrt(PSD_Y_Energy[ipsd]/2.))
                if(PSD_Y_Energy_corr[ipsd] > 0):                                             h_psd_chargeY_corr.Fill(np.sqrt(PSD_Y_Energy_corr[ipsd]/2.))
                if(psd_vec_Y_gid[ipsd][pos_max_len] == 512 and array_lengthY[0]!= -99999.):  h_psd_corr_ID512.Fill(array_lengthY[0],PsdEC_tmpY)

            if(len(psd_vec_X_E[ipsd]) > 0 ):
                pos_max_len = np.argmax(psd_vec_X_pathlength[ipsd]); lengthX = [-99999.,-99999.];  array_lengthX = array('d',lengthX);  test_posX = False;  PsdEC_tmpX = -1.
                if opts.mc:              test_posX  = DmpVSvc.gPsdECor.GetPathLPMC(psd_vec_X_gid[ipsd][pos_max_len], track_slope, track_impact_point, array_lengthX)
                else:                    test_posX  = DmpVSvc.gPsdECor.GetPathLengthPosition(psd_vec_X_gid[ipsd][pos_max_len], track_slope, track_impact_point, array_lengthX)
                if(test_posX == True):   PsdEC_tmpX = DmpVSvc.gPsdECor.GetPsdECor(psd_vec_X_gid[ipsd][pos_max_len],array_lengthX[0]/10.)
                AttCorX0                = DmpVSvc.gPsdECor.GetPsdMipAttESp3(psd_vec_X_gid[ipsd][pos_max_len], 0, array_lengthX[0])    
                AttCorX1                = DmpVSvc.gPsdECor.GetPsdMipAttESp3(psd_vec_X_gid[ipsd][pos_max_len], 1, array_lengthX[0]) 
                lay                     = DmpPsdBase.GetLayerID(psd_vec_X_gid[ipsd][pos_max_len])
                bar                     = DmpPsdBase.GetStripID(psd_vec_X_gid[ipsd][pos_max_len])                                                              
                PSD_X_Energy[ipsd]      = psd_vec_X_E[ipsd][pos_max_len]
                PSD_X_Energy_corr[ipsd] = psd_vec_X_E[ipsd][pos_max_len]*PsdEC_tmpX
                if(len(psd_vec_X_ES0[ipsd]) > 0):
                    PSD_X_ES0_corr[ipsd] = np.sqrt(psd_vec_X_ES0[ipsd][pos_max_len]/AttCorX0*10./array_lengthX[1])                      #Charge After Attenuation Correction
                    if opts.data:  PSD_X_ES0_corr[ipsd] = DmpVSvc.gPsdECor.GetQuenchEqalCalFunTwoEnd(lay, bar, 0, PSD_X_ES0_corr[ipsd]) #Quenching & Equalization Correction (only for FD)
                else: PSD_X_ES0_corr[ipsd] = -1.
                if(len(psd_vec_X_ES1[ipsd]) > 0): 
                    PSD_X_ES1_corr[ipsd] = np.sqrt(psd_vec_X_ES1[ipsd][pos_max_len]/AttCorX1*10./array_lengthX[1])
                    if opts.data: PSD_X_ES1_corr[ipsd] = DmpVSvc.gPsdECor.GetQuenchEqalCalFunTwoEnd(lay, bar, 1, PSD_X_ES1_corr[ipsd])
                else: PSD_X_ES1_corr[ipsd] = -1.
                PSD_X_ES0ES1_corr[ipsd] = (PSD_X_ES0_corr[ipsd] + PSD_X_ES1_corr[ipsd])/2.0
                #Position Correction (only for FD)
                if opts.data:  PSD_X_ES0ES1_corr[ipsd] = DmpVSvc.gPsdECor.GetPosCorrectedCharge(lay, bar, array_lengthX[0], PSD_X_ES0ES1_corr[ipsd])
                PSD_X_HitTrackY[ipsd]     = array_lengthX[0] 
                PSD_X_pathlength[ipsd]    = array_lengthX[1]
                PSD_X_CenterPos[ipsd]     = psd_vec_X_pos[ipsd][pos_max_len]
                h_psd_GlobalID.Fill(psd_vec_X_gid[ipsd][pos_max_len])
                if(PSD_X_Energy[ipsd] > 0.):                                                   h_psd_chargeX.Fill(np.sqrt(PSD_X_Energy[ipsd]/2.))          
                if(PSD_X_Energy_corr[ipsd] > 0.):                                              h_psd_chargeX_corr.Fill(np.sqrt(PSD_X_Energy_corr[ipsd]/2.))    
                if(psd_vec_X_gid[ipsd][pos_max_len] == 5504 and array_lengthX[0] != -99999.):  h_psd_corr_ID5504.Fill(array_lengthX[0],PsdEC_tmpX)
        for ii in xrange(2):
            if(PSD_Y_ES0ES1_corr[ii] > 0.): 
                psdvec.append(PSD_Y_ES0ES1_corr[ii])
                psdvec_pathlength.append(PSD_Y_pathlength[ii])
        for ii in xrange(2):
            if(PSD_X_ES0ES1_corr[ii] > 0.): 
                psdvec.append(PSD_X_ES0ES1_corr[ii])
                psdvec_pathlength.append(PSD_X_pathlength[ii])
     
        sum_len_psd_vec_X_E = len(psd_vec_X_E[0]) + len(psd_vec_X_E[1])
        sum_len_psd_vec_Y_E = len(psd_vec_Y_E[0]) + len(psd_vec_Y_E[1])
        for ipsd in xrange(0,2):
            if(PSD_Y_Energy_corr[ipsd] > 0.):   h_psd_chargeY_before.Fill(np.sqrt(PSD_Y_Energy_corr[ipsd]/2.))
            if(PSD_X_Energy_corr[ipsd] > 0.):   h_psd_chargeX_before.Fill(np.sqrt(PSD_X_Energy_corr[ipsd]/2.))
        ### Cut10 : The event must have at least one signal in the layer X and in the layer Y of the PSD.
        if(sum_len_psd_vec_Y_E == 0 or sum_len_psd_vec_X_E == 0): continue
        for ipsd in xrange(0,2):
            if(PSD_Y_Energy_corr[ipsd] > 0.):    h_psd_chargeY_after.Fill(np.sqrt(PSD_Y_Energy_corr[ipsd]/2.))
            if(PSD_X_Energy_corr[ipsd] > 0.):    h_psd_chargeX_after.Fill(np.sqrt(PSD_X_Energy_corr[ipsd]/2.))
        h_energy[9].Fill(etot)
        if opts.mc: fill_mc_histos(9, etot, etot_truth, theta_truth, 2.6, good_event, h_energy_truth, h_energy_matrix, h_energy_weight, h_energy_truth_weight, h_energy_truth_theta, h_energy_good, h_energy_bad) 

        ####### PSD Fill Corrected value
        fPSD_nhits[0]        = pev.NEvtPsdHits()
        fPSD_EnergyG[0]      = pev.pEvtPsdRec().GetTotalEnergy()/1000.
        for ipsd in xrange(0,nlayer_psd):
            fPSD_Y_Energy[ipsd]       = PSD_Y_Energy[ipsd]
            fPSD_X_Energy[ipsd]       = PSD_X_Energy[ipsd]
            fPSD_X_Charge[ipsd]       = PSD_X_ES0ES1_corr[ipsd]
            fPSD_Y_Charge[ipsd]       = PSD_Y_ES0ES1_corr[ipsd]
            fPSD_Y_Energy_corr[ipsd]  = PSD_Y_Energy_corr[ipsd]
            fPSD_X_Energy_corr[ipsd]  = PSD_X_Energy_corr[ipsd]
            fPSD_X_pathlength[ipsd]   = PSD_X_pathlength[ipsd]
            fPSD_Y_pathlength[ipsd]   = PSD_Y_pathlength[ipsd] 
            fPSD_X_HitTrackY[ipsd]    = PSD_X_HitTrackY[ipsd]
            fPSD_Y_HitTrackX[ipsd]    = PSD_Y_HitTrackX[ipsd]
            fPSD_X_CenterPos[ipsd]    = PSD_X_CenterPos[ipsd]
            fPSD_Y_CenterPos[ipsd]    = PSD_Y_CenterPos[ipsd]
            fPSD_Y_STK_pos[ipsd]      = track_impact_point.y()+track_slope.y()*(PSDz[ipsd]-track_impact_point.z()) # 0, 1
            fPSD_X_STK_pos[ipsd]      = track_impact_point.x()+track_slope.x()*(PSDz[ipsd+2]-track_impact_point.z()) # 2, 3
        ####### PSD Get Largest value
        if(sum_len_psd_vec_X_E>0): 
            fPSD_X_Emax_global[0] = np.max([e for layer in psd_vec_X_E for e in layer])
            for ilayer, (e_list, pos_list) in enumerate(zip(psd_vec_X_E, psd_vec_X_pos)):
                if not e_list or not pos_list or len(e_list) != len(pos_list):
                    fPSD_X_Emax_layer[ilayer] = -1
                    fPSD_X_Emax_pos[ilayer] = -1
                    continue
                e_arr = np.asarray(e_list, dtype=float)
                if np.any(np.isnan(e_arr)):
                    idx_max = np.nanargmax(e_arr)  # ignore NaN
                else:
                    idx_max = np.argmax(e_arr)
                fPSD_X_Emax_layer[ilayer]    = e_arr[idx_max]
                fPSD_X_Emax_pos[ilayer] = pos_list[idx_max]
        if(sum_len_psd_vec_Y_E>0): 
            fPSD_Y_Emax_global[0] = np.max([e for layer in psd_vec_Y_E for e in layer])
            for ilayer, (e_list, pos_list) in enumerate(zip(psd_vec_Y_E, psd_vec_Y_pos)):
                if not e_list or not pos_list or len(e_list) != len(pos_list):
                    fPSD_Y_Emax_layer[ilayer] = -1
                    fPSD_Y_Emax_pos[ilayer] = -1
                    continue
                e_arr = np.asarray(e_list, dtype=float)
                if np.any(np.isnan(e_arr)):
                    idx_max = np.nanargmax(e_arr)  # ignore NaN
                else:
                    idx_max = np.argmax(e_arr)
                fPSD_Y_Emax_layer[ilayer]    = e_arr[idx_max]
                fPSD_Y_Emax_pos[ilayer] = pos_list[idx_max]

        EX0 = max(0.0, PSD_X_Energy_corr[0]);  EY0 = max(0.0, PSD_Y_Energy_corr[0])
        EX1 = max(0.0, PSD_X_Energy_corr[1]);  EY1 = max(0.0, PSD_Y_Energy_corr[1])
        LX0 = max(0.0, PSD_X_pathlength[0]);   LY0 = max(0.0, PSD_Y_pathlength[0])
        LX1 = max(0.0, PSD_X_pathlength[1]);   LY1 = max(0.0, PSD_Y_pathlength[1])
        CX0 = max(0.0, PSD_X_ES0ES1_corr[0]);  CY0 = max(0.0, PSD_Y_ES0ES1_corr[0])
        CX1 = max(0.0, PSD_X_ES0ES1_corr[1]);  CY1 = max(0.0, PSD_Y_ES0ES1_corr[1])
        denomX = LX0 + LX1
        denomY = LY0 + LY1
        if(denomX <= 0): fPSD_X_Eloss[0] = -999.
        else:            fPSD_X_Eloss[0] = 10.0 * (EX0 + EX1) / denomX
        if(denomY <= 0): fPSD_Y_Eloss[0] = -999.
        else:            fPSD_Y_Eloss[0] = 10.0 * (EY0 + EY1) / denomY
        if(denomX + denomY <= 0): fPSD_PathWeighted_Charge[0] = -999.
        else:                     fPSD_PathWeighted_Charge[0] = (LX0 * CX0 + LX1 * CX1 + LY0 * CY0 + LY1 * CY1 ) / (denomX + denomY)
                
        psd_charge_layer = -999.
        psd_charge_path = -999.
        #print 'Event: ', iev, psdvec
        if(len(psdvec)==0):
            print 'There is no charge value!'
        elif(len(psdvec)==1):
            psd_charge_layer  = psdvec[0]
            psd_charge_path   = psdvec[0]
            #print 'Only one value used for charge calculation: ', psd_charge_layer
        elif(len(psdvec)>1 and len(psdvec)<5):
            PSDdiff = True
            for iQ in xrange(1,len(psdvec)):
                PSDdiff = PSDdiff and (abs(psdvec[iQ-1] - psdvec[iQ]) < 1) # consider only data before fragmentation (diff = 1)
                if((iQ == 1) and (not PSDdiff)):
                    psd_sum = psdvec[iQ-1]
                    psd_sum_weight = psdvec[iQ-1]*psdvec_pathlength[iQ-1]
                    psd_nlay = 1.
                    psd_nlayweight = psdvec_pathlength[iQ-1]
                elif((iQ == 1) and (PSDdiff)):
                    psd_sum = psdvec[iQ-1] + psdvec[iQ]
                    psd_sum_weight = (psdvec[iQ-1]*psdvec_pathlength[iQ-1]) + (psdvec[iQ]*psdvec_pathlength[iQ]) 
                    psd_nlay = 2.
                    psd_nlayweight = (psdvec_pathlength[iQ-1] + psdvec_pathlength[iQ])
                elif((iQ !=1) and (PSDdiff)):
                    psd_sum = psd_sum + psdvec[iQ]
                    psd_sum_weight = psd_sum_weight + (psdvec[iQ] * psdvec_pathlength[iQ])
                    psd_nlay = psd_nlay + 1.
                    psd_nlayweight = psd_nlayweight + psdvec_pathlength[iQ] 
                else:
                    break
            psd_charge_layer  = psd_sum/psd_nlay
            psd_charge_path   = psd_sum_weight/psd_nlayweight
            #print 'The global charge value is ', psd_sum, ' divided by ', psd_nlay, ' that gives: ', psd_charge_layer
        else:
            print 'Houston, we have a problem!'

        fPSD_LayerAverage_Charge[0] = psd_charge_layer
        fPSD_PathAverage_Charge[0]  = psd_charge_path

        ### Cut11 :  Reduce the interaction in PSD module
        # if(log10(pev.pEvtPsdRec().GetTotalEnergy()/pev.pEvtBgoRec().GetTotalEnergy()) - pev.NEvtPsdHits() / 80. > -3 ): continue
        ### Cut12 : Charge < 3.5, only consider the Helium and Proton.
        if( fPSD_PathWeighted_Charge[0] >=3.5 ): continue
        if( fSTK_Charge_etaCorr_avg[0] >=3.5 ): continue
        h_energy[10].Fill(etot)
        if opts.mc: fill_mc_histos(10, etot, etot_truth, theta_truth, 2.6, good_event, h_energy_truth, h_energy_matrix, h_energy_weight, h_energy_truth_weight, h_energy_truth_theta, h_energy_good, h_energy_bad) 

        ########### FILL STK Branch ####################
        for iplane in xrange(0,nlayer_stk):
            fSTK_X_ADC[iplane]           = cluster_X_adc[iplane]
            fSTK_Y_ADC[iplane]           = cluster_Y_adc[iplane]
            fSTK_X_ADC_etaCorr[iplane]   = cluster_X_adc_etacorr[iplane]
            fSTK_Y_ADC_etaCorr[iplane]   = cluster_Y_adc_etacorr[iplane]
            fSTK_X_position[iplane]      = cluster_X_position[iplane]
            fSTK_Y_position[iplane]      = cluster_Y_position[iplane]

        fSTK_ntracks[0]          = pev.NStkKalmanTrack()
        fSTK_nclusters[0]        = pev.NStkSiCluster()
        fSTK_trackIP[0]          = track_impact_point.x()
        fSTK_trackIP[1]          = track_impact_point.y()
        fSTK_trackIP[2]          = track_impact_point.z()
        fSTK_trackDirection[0]   = track_slope.x()
        fSTK_trackDirection[1]   = track_slope.y()

        print("N Clusters = {}".format(pev.NStkSiCluster()))
        for ihit in xrange(0, pev.NStkSiCluster()):
            cluster = stkclusters.ConstructedAt(ihit)
            # fSTK_cluster_E.push_back(cluster.getEnergy())
            # fSTK_cluster_X.push_back(cluster.GetX())
            # fSTK_cluster_Y.push_back(cluster.GetY())
            # fSTK_cluster_Z.push_back(cluster.GetZ())
            fSTK_cluster_H.push_back(cluster.GetH())
            if (cluster.isX()): fSTK_cluster_plane.push_back(cluster.getPlane() * 2 + 1) # print("Xplane id={}, x={}, y={}, z={}, h={}, plane={}, E={} MeV").format(ihit,cluster.GetX(),cluster.GetY(),cluster.GetZ(),cluster.GetH(),cluster.getPlane(), cluster.getEnergy())
            if (cluster.isY()): fSTK_cluster_plane.push_back(cluster.getPlane() * 2)     # print("Yplane id={}, x={}, y={}, z={}, h={}, plane={}, E={} MeV").format(ihit,cluster.GetX(),cluster.GetY(),cluster.GetZ(),cluster.GetH(),cluster.getPlane(), cluster.getEnergy())

        ########### FILL BGO Branch ####################
        EBarLayers         = [[]for _ in range(14)];         eCoreMaxLayer      = [[]for _ in range(14)]
        PosBarLayers       = [[]for _ in range(14)];         eCoreCoordMaxLayer = [[]for _ in range(14)]
        PosXBarLayers      = [[]for _ in range(14)];         eCoreLayer         = [[]for _ in range(14)]
        PosYBarLayers      = [[]for _ in range(14)];         eCoreCoordLayer    = [[]for _ in range(14)]
        rmsLayer           = [[0.]for _ in range(14)];       sumRMS = 0.
        bgo_energy_array = np.zeros(308)
        for ihit in xrange(0,pev.NEvtBgoHits()):
            hitE  = pev.pEvtBgoHits().fEnergy[ihit]
            layID = pev.pEvtBgoHits().GetLayerID(ihit)
            barID = (pev.pEvtBgoHits().fGlobalBarID[ihit] >> 6) & 0x1f
            index = barID + 22 * layID
            bgo_energy_array[index]  += pev.pEvtBgoHits().fEnergy[ihit]/1000.
            EBarLayers[layID].append(hitE)
            PosBarLayers[layID].append(barID)
            PosXBarLayers[layID].append(pev.pEvtBgoHits().GetHitX(ihit))
            PosYBarLayers[layID].append(pev.pEvtBgoHits().GetHitY(ihit))
            # print "index={}, layID = {}, barID = {} , x = {}, y = {}, z={} ".format(index, layID, barID, pev.pEvtBgoHits().GetHitX(ihit), pev.pEvtBgoHits().GetHitY(ihit), pev.pEvtBgoHits().GetHitZ(ihit) )
        
        for ibgo in xrange(0,nlayer_bgo):
            if(ibgo%2==0):                 fBGO_Rec_STK_Pos[ibgo]=track_impact_point.y()+track_slope.y()*(BGOz_Center[ibgo]-track_impact_point.z())    
            if(ibgo%2==1):                 fBGO_Rec_STK_Pos[ibgo]=track_impact_point.x()+track_slope.x()*(BGOz_Center[ibgo]-track_impact_point.z())  

        for ibgo in xrange(0,nlayer_bgo):
            fBGO_Layer_Energy[ibgo] = bgorec.GetELayer(ibgo)/1000.
            fBGO_Layer_Hits[ibgo]   = bgorec.GetLayerHits()[ibgo]
            fBGO_CoG[ibgo]          = bgorec.GetCoG()[ibgo]
            fBGO_RMS2[ibgo]         = bgorec.GetRMS2()[ibgo]
            maxEneLay = 0
            maxEneLaypos = -9
            maxPosLay = -999
            maxPosX   = -999.
            maxPosY   = -999.
            if len(EBarLayers[ibgo])!= 0 : 
                maxEneLay    = np.max(EBarLayers[ibgo])
                maxEneLaypos = np.argmax(EBarLayers[ibgo])
                maxPosLay    = PosBarLayers[ibgo][maxEneLaypos]
                maxPosX      = PosXBarLayers[ibgo][maxEneLaypos]
                maxPosY      = PosYBarLayers[ibgo][maxEneLaypos] 
                if(ibgo%2 == 0):                    fBGO_Emax_Bar_Pos[ibgo]=maxPosY  
                if(ibgo%2 == 1):                    fBGO_Emax_Bar_Pos[ibgo]=maxPosX  
                barID = int(math.floor(fBGO_Rec_STK_Pos[ibgo]/27.5)) + 11
                index = int(barID + 22 * ibgo)
                if ( barID >= 1 and barID <= 20 ): fBGO_ShowerAxis_Energy[ibgo] = bgo_energy_array[index-1] + bgo_energy_array[index] + bgo_energy_array[index+1] # ;print "layID = {}, barID = {}, index = {}, energy={},{},{},  showeraxis_energy = {}".format(ibgo, barID, index,bgo_energy_array[index-1], bgo_energy_array[index], bgo_energy_array[index+1], fBGO_ShowerAxis_Energy[ibgo])
                elif barID == 0:                   fBGO_ShowerAxis_Energy[ibgo] = bgo_energy_array[index]   + bgo_energy_array[index+1]                           # ;print "layID = {}, barID = {}, index = {}, energy={},{}, showeraxis_energy = {}".format(ibgo, barID, index, bgo_energy_array[index], bgo_energy_array[index+1], fBGO_ShowerAxis_Energy[ibgo])
                elif barID == 21:                  fBGO_ShowerAxis_Energy[ibgo] = bgo_energy_array[index-1] + bgo_energy_array[index]                             # ;print "layID = {}, barID = {}, index = {}, energy={},{}, showeraxis_energy = {}".format(ibgo, barID, index, index,bgo_energy_array[index-1], bgo_energy_array[index], fBGO_ShowerAxis_Energy[ibgo])

            if(maxEneLay > 0.):
                barpos = maxPosX  if  ibgo%2 else  maxPosY
                eCoreMaxLayer[ibgo] = maxEneLay
                eCoreCoordMaxLayer[ibgo] = maxEneLay*barpos
                eCoreLayer[ibgo] = maxEneLay 
                eCoreCoordLayer[ibgo] = maxEneLay*barpos
                bar_less1 = -9 ;          bar_plus1 = -9
                if(PosBarLayers[ibgo][maxEneLaypos] > 0 and PosBarLayers[ibgo][maxEneLaypos] < 21):
                    if((PosBarLayers[ibgo][maxEneLaypos] - 1) in PosBarLayers[ibgo]):
                        bar_less1 = PosBarLayers[ibgo].index(PosBarLayers[ibgo][maxEneLaypos] - 1)
                        if((PosBarLayers[ibgo][maxEneLaypos] + 1) in PosBarLayers[ibgo]):
                            bar_plus1 = PosBarLayers[ibgo].index(PosBarLayers[ibgo][maxEneLaypos] + 1)
                if(bar_less1 != -9):
                    eCoreLayer[ibgo] += EBarLayers[ibgo][bar_less1]
                    eCoreCoordLayer[ibgo] += EBarLayers[ibgo][bar_less1]*PosXBarLayers[ibgo][bar_less1] if ibgo%2 else EBarLayers[ibgo][bar_less1]*PosYBarLayers[ibgo][bar_less1]
                if(bar_plus1 != -9):
                    eCoreLayer[ibgo] += EBarLayers[ibgo][bar_plus1]
                    eCoreCoordLayer[ibgo] += EBarLayers[ibgo][bar_plus1]*PosXBarLayers[ibgo][bar_plus1] if ibgo%2 else EBarLayers[ibgo][bar_plus1]*PosYBarLayers[ibgo][bar_plus1]
                #print "OK up to here..."
                eCoreCoordLayer[ibgo] /= eCoreLayer[ibgo]
                # ok print "lay ", ibgo,   eCoreCoordLayer[ibgo]
                for ibar in xrange(0,len(EBarLayers[ibgo])):
                    rmsLayer[ibgo] += EBarLayers[ibgo][ibar]*(PosXBarLayers[ibgo][ibar]-eCoreCoordLayer[ibgo])*(PosXBarLayers[ibgo][ibar]-eCoreCoordLayer[ibgo]) if ibgo%2 else EBarLayers[ibgo][ibar]*(PosYBarLayers[ibgo][ibar]-eCoreCoordLayer[ibgo])*(PosYBarLayers[ibgo][ibar]-eCoreCoordLayer[ibgo])
                    #print " rms ibar ", PosXBarLayers[ibgo][ibar], PosYBarLayers[ibgo][ibar] , " lay ", ibgo, rmsLayer[ibgo] 
                #print rmsLayer[ibgo], len(EBarLayers[ibgo])
            if(maxEneLay > 0.): rmsLayer[ibgo]  = np.sqrt(rmsLayer[ibgo]/sum(EBarLayers[ibgo]))
            else :              rmsLayer[ibgo] = 0
            sumRMS += rmsLayer[ibgo]
        Xtr = sumRMS*sumRMS*sumRMS*sumRMS*(sum(EBarLayers[13])/etot)/8000000.
        BGO_E_MIP = pev.pEvtBgoHits().GetMIPsEnergy()/1000.
        # print "MIP ENERGY !!! = {}".format( pev.pEvtBgoHits().GetMIPsEnergy() ) 
        if (fBGO_ShowerAxis_Energy[0] <= 0):  fBGO_ShowerAxis_Change[0] = -9.
        else:                                 fBGO_ShowerAxis_Change[0] = math.log10(fBGO_ShowerAxis_Energy[0] / pev.pEvtBgoHits().GetMIPsEnergy() * 1000. )
        fBGO_ShowerAxis_Accumu[0]     = fBGO_ShowerAxis_Energy[0]
        fBGO_ShowerAxis_Accumu_err[0] = fBGO_ShowerAxis_Accumu[0] * 0.3  # Simplify
        h_bgo_ene_lay[0].Fill((bgorec.GetELayer(0))/1000.)
        for ibgo in xrange(1,nlayer_bgo):
            h_bgo_ene_lay[ibgo].Fill((bgorec.GetELayer(ibgo))/1000.)
            # print " {} = {} , {} = {}".format(ibgo-1, fBGO_ShowerAxis_Energy[ibgo - 1], ibgo, fBGO_ShowerAxis_Energy[ibgo])
            if ( fBGO_ShowerAxis_Energy[ibgo - 1] == 0 or fBGO_ShowerAxis_Energy[ibgo] == 0 ):  fBGO_ShowerAxis_Change[ibgo] = -5.
            else:                                                                               fBGO_ShowerAxis_Change[ibgo] = math.log10(fBGO_ShowerAxis_Energy[ibgo] / fBGO_ShowerAxis_Energy[ibgo-1])
            fBGO_ShowerAxis_Accumu[ibgo]     = fBGO_ShowerAxis_Accumu[ibgo-1] + fBGO_ShowerAxis_Energy[ibgo]
            fBGO_ShowerAxis_Accumu_err[ibgo] = fBGO_ShowerAxis_Accumu[ibgo] * 0.3  # Simplify
        
        # 1. Prepare fitting Array
        x_vals = np.arange(14) + 0.5
        b_vals = np.array(fBGO_ShowerAxis_Energy)
        y_vals = np.array(fBGO_ShowerAxis_Accumu)
        y_errs = np.array(fBGO_ShowerAxis_Accumu_err)
        peak_idx = np.argmax(fBGO_ShowerAxis_Change)

        # 2. Mod sigmoid function (done, above)
        # 3. Initial Value for fitting
        p0 = [BGO_E_MIP ,b_vals[0], y_vals[-1], 6.0, 1.0]  # MIP_BGO, Ymin, Ymax, Xmid, Sigma
        lower_bounds = [BGO_E_MIP*1e-3 ,               0,  np.max(b_vals), -20,   1e-4]
        upper_bounds = [BGO_E_MIP*1e3  ,  np.max(b_vals),            10e6,  20,   1e2]
        p0 = np.clip(p0, lower_bounds, upper_bounds)

        # Debug print (Python 2.7 compatible)
        # print("[DEBUG] BGO_AxisEnergy_Accumu = {}".format( fBGO_ShowerAxis_Accumu))
        # print("[DEBUG] BGO_AxisEnergy_Accumu_err = {}".format( fBGO_ShowerAxis_Accumu_err))
        # print("[DEBUG] peak_idx = {} ".format(peak_idx))
        # print("[DEBUG] Fitting range: [{}, 14.5]".format(math.floor(Xmid - 2*Sigma)))
        # print("[DEBUG] Selected x_vals_Dev = {}".format(x_vals_Dev))
        # print("[DEBUG] Selected y_vals_Dev = {}".format(y_vals_Dev))
        # print("[DEBUG] Selected y_errs_Dev = {}".format(y_errs_Dev))

        # 4. Fit
        try:
            popt, pcov = curve_fit(modified_sigmoid, x_vals, y_vals, sigma=y_errs, p0=p0, bounds=(lower_bounds, upper_bounds), absolute_sigma=True, maxfev=10000)
            MIP_BGO, Ymin, Ymax, Xmid, Sigma = popt
            fit_vals      = modified_sigmoid(x_vals, *popt)
            fFit_Xmid[0]  = Xmid
            fFit_Sigma[0] = Sigma
            # === chi2 ===
            residuals = (y_vals - fit_vals) / y_errs
            chi2 = np.sum(residuals**2)
            ndf  = len(y_vals) - len(popt)
            fFit_Chi2NDF[0] = chi2 / ndf
            # fFit_ResRel[0]  = np.sqrt(np.mean(((y_vals - fit_vals) / y_vals)**2))
            # for ibgo in xrange(0,nlayer_bgo):
            #     if y_vals[ibgo] > 0 and np.isfinite(y_vals[ibgo]):
            #         fFit_ResRel_Layer[ibgo] = (y_vals[ibgo] - fit_vals[ibgo]) / y_vals[ibgo]
            #     else:
            #         fFit_ResRel_Layer[ibgo] = 0.

            # print("[DEBUG] Xmid  = {}".format(Xmid))
            # print("[DEBUG] Sigma = {}".format(Sigma))
            # print("[DEBUG] chi2  = {}".format(chi2))
            # print("[DEBUG] ndf   = {}".format(ndf))
            # print("[DEBUG] chi2/ndf  = {}".format(chi2 / ndf))
            if opts.mc:
                fMC_Xine_Verti[0] = ((stopZ_parent - 46) / 29. - Xmid)/ Sigma                                    # 29mm  BGO layer vertical depth
                fMC_Xine_Slant[0] = ((stopZ_parent - 46) / math.cos(theta_truth*math.pi/180.)/29. - Xmid)/ Sigma # 29mm  BGO layer vertical depth
        except Exception as e:
            print("[WARN] BGO Layer Profile Fitting failed at Event:", iev, ":", e)
            Xmid  = peak_idx + 0.5  # fallback
            Sigma = 0.5                                               # fallback
            Ymax  = np.log10(pev.pEvtPsdRec().GetTotalEnergy()/1000.) # fallback

        # hBGO4 & hBGO5
        BGO_LayerEnergy_Accumu            = np.cumsum(BGO_LayerEnergy/1000.)        # GeV
        BGO_LayerEnergy_Accumu_err        = 0.3 * np.sqrt(BGO_LayerEnergy_Accumu)   # Simplify
        BGO_LayerEnergy_Accumu_Change     = np.zeros(nlayer_bgo)
        BGO_LayerEnergy_Accumu_Change_err = np.zeros(nlayer_bgo)
        for i in range(nlayer_bgo):
            if i == 0:
                BGO_LayerEnergy_Accumu_Change[i]     = np.log10(BGO_LayerEnergy_Accumu[i] / BGO_E_MIP)
                if BGO_LayerEnergy_Accumu[i] > 0:
                    BGO_LayerEnergy_Accumu_Change_err[i] = (1.0 / np.log(10)) * (BGO_LayerEnergy_Accumu_err[i] / BGO_LayerEnergy_Accumu[i])
                else:
                    BGO_LayerEnergy_Accumu_Change_err[i] = 0.0
            else:
                if BGO_LayerEnergy_Accumu[i-1] > 0 and BGO_LayerEnergy_Accumu[i] > 0:
                    BGO_LayerEnergy_Accumu_Change[i] = math.log10(BGO_LayerEnergy_Accumu[i] / BGO_LayerEnergy_Accumu[i-1])
                    
                    # Covariance
                    k2 = 0.3**2
                    var_acc  = k2 * BGO_LayerEnergy_Accumu[i]
                    var_prev = k2 * BGO_LayerEnergy_Accumu[i-1]
                    cov_acc_prev = k2 * BGO_LayerEnergy_Accumu[i-1]
                    
                    term = var_acc / (BGO_LayerEnergy_Accumu[i]**2) + var_prev / (BGO_LayerEnergy_Accumu[i-1]**2) - 2.0 * cov_acc_prev / (BGO_LayerEnergy_Accumu[i] * BGO_LayerEnergy_Accumu[i-1])
                    if term < 0.0 and term > -1e-12:  # tolerence
                        term = 0.0
                    elif term < 0.0:
                        term = 0.0
                    BGO_LayerEnergy_Accumu_Change_err[i] = (1.0 / math.log(10)) * math.sqrt(term)
                else:
                    BGO_LayerEnergy_Accumu_Change[i]     = 0.0
                    BGO_LayerEnergy_Accumu_Change_err[i] = 0.0

        # constraint fitting x value from Xmid - 2 * Sigma as the initial value till 14
        fit_low  = min(math.floor(Xmid - 2*Sigma), 10.5)
        fit_high = 13.5
        mask = (x_vals >= fit_low) & (x_vals <= fit_high)
        # 1. Prepare fitting Array
        x_vals_Dev = x_vals[mask]
        y_vals_Dev = BGO_LayerEnergy_Accumu_Change[mask]
        y_errs_Dev = BGO_LayerEnergy_Accumu_Change_err[mask]

        # Debug print (Python 2.7 compatible)
        # print("[DEBUG] BGO_LayerEnergy_Accumu = {}".format( BGO_LayerEnergy_Accumu))
        # print("[DEBUG] BGO_LayerEnergy_Accumu_err = {}".format( BGO_LayerEnergy_Accumu_err))
        # print("[DEBUG] Xmid = {}, Sigma = {}".format(Xmid, Sigma))
        # print("[DEBUG] Fitting range: [{}, 14.5]".format(math.floor(Xmid - 2*Sigma)))
        # print("[DEBUG] Selected x_vals_Dev = {}".format(x_vals_Dev))
        # print("[DEBUG] Selected y_vals_Dev = {}".format(y_vals_Dev))
        # print("[DEBUG] Selected y_errs_Dev = {}".format(y_errs_Dev))

        # 2. Mod sigmoid_Dev function (done, above)
        # 3. Initial Value for fitting
        p0_Dev = [Ymax, Xmid, Sigma]
        lower_bounds_Dev = [0.0   , 1e-4,  1e-4]
        upper_bounds_Dev = [100.0  , 1e2,   1e2]
        p0_Dev = np.clip(p0_Dev, lower_bounds_Dev, upper_bounds_Dev)
        try:
            popt, pcov = curve_fit(modified_DepEnergy_Dev, x_vals_Dev, y_vals_Dev,  sigma=y_errs_Dev, p0=p0_Dev, bounds=(lower_bounds_Dev, upper_bounds_Dev), absolute_sigma=True, maxfev=10000)
            # popt, pcov = curve_fit(modified_DepEnergy_Dev, x_vals_Dev, y_vals_Dev,  sigma=y_errs_Dev, p0=p0_Dev, absolute_sigma=True, maxfev=10000)
            A0, S0, BKG0 = popt
            fit_vals_Dev = modified_DepEnergy_Dev(x_vals_Dev, *popt)
            # chi2 / NDF
            fFitTail_A[0]     = A0
            fFitTail_Sigma[0] = S0
            fFitTail_bkg[0]   = BKG0
            residuals_Dev = (y_vals_Dev - fit_vals_Dev) / y_errs_Dev
            chi2_Dev = np.sum(residuals_Dev**2)
            ndf_Dev  = len(y_vals_Dev) - len(popt)
            fFitTail_Chi2NDF[0] = chi2_Dev / ndf_Dev
            # print("[DEBUG] FitTail_A[0]     = {}".format(A0))
            # print("[DEBUG] FitTail_Sigma[0] = {}".format(S0))
            # print("[DEBUG] FitTail_bkg[0]   = {}".format(BKG0))
            # print("[DEBUG] chi2 = {}".format(chi2_Dev))
            # print("[DEBUG] ndf  = {}".format(ndf_Dev))
            # print("[DEBUG] chi2/ndf  = {}".format(chi2_Dev / ndf_Dev))
        except Exception as e:
            print("[WARN] BGO Layer Profile Fitting failed at Event:", iev, ":", e)


        # print "RMS computed"
        y_proj_rec_PSD_up        = pevspace_api.GetDirectionBGOInteceptY() + PSDz[0]* pevspace_api.GetDirectionBGOSlopeY() # BGO-track proj on PSD YZ view of "high" layer
        fBGOtrack_to_PSD_topY[0] = y_proj_rec_PSD_up
        fBGO_phi[0]              = phi_bgo
        fBGO_theta[0]            = theta_bgo
        fSTK_theta[0]            = theta_stk
        # BGO energy
        fBGO_EnergyG[0]           = etot
        fBGO_EnergyG_SatCorr[0]   = etot_SatCorr[0]
        fBGO_EnergyG_SatCorr[1]   = etot_SatCorr[1]
        fBGO_EnergyG_MLSatCorr[0] = etot_MLSatCorr[0]
        fBGO_EnergyG_MLSatCorr[1] = etot_MLSatCorr[1]
        if opts.mc:
            fBGO_EnergyG_Quench[0]               = etot_quench
            fBGO_EnergyG_SatCorr_Quench[0]       = etot_SatCorr_Quench[0]
            fBGO_EnergyG_SatCorr_Quench[1]       = etot_SatCorr_Quench[1]
            fBGO_EnergyG_MLSatCorr_Quench[0]     = etot_MLSatCorr_Quench[0]
            fBGO_EnergyG_MLSatCorr_Quench[1]     = etot_MLSatCorr_Quench[1]
            fBGO_ShowerAxis_Xproj_toBot_Truth[0] = x_proj_truth_BGOBot
            fBGO_ShowerAxis_Yproj_toBot_Truth[0] = y_proj_truth_BGOBot
            fBGO_ShowerAxis_Xproj_toTop_Truth[0] = x_proj_truth_BGOTop
            fBGO_ShowerAxis_Yproj_toTop_Truth[0] = y_proj_truth_BGOTop
            fBGO_MIP[0]                         = pev.pEvtHeader().GeneratedTrigger(1) | pev.pEvtHeader().GeneratedTrigger(2)
            fBGO_HET[0]                         = pev.pEvtHeader().GeneratedTrigger(3)
            fBGO_LET[0]                         = pev.pEvtHeader().GeneratedTrigger(4)
            fBGO_UBT[0]                         = pev.pEvtHeader().GeneratedTrigger(0)
        if opts.data:   
            fBGO_MIP[0]                         = ( pev.pEvtHeader().EnabledTrigger(1) & pev.pEvtHeader().GeneratedTrigger(1) ) | ( pev.pEvtHeader().EnabledTrigger(2) & pev.pEvtHeader().GeneratedTrigger(2) )
            fBGO_HET[0]                         = ( pev.pEvtHeader().EnabledTrigger(3) & pev.pEvtHeader().GeneratedTrigger(3) )
            fBGO_LET[0]                         = ( pev.pEvtHeader().EnabledTrigger(4) & pev.pEvtHeader().GeneratedTrigger(4) )
            fBGO_UBT[0]                         = ( pev.pEvtHeader().EnabledTrigger(0) & pev.pEvtHeader().GeneratedTrigger(0) )
            
        fBGO_Bar_Total[0]                   = pev.NEvtBgoHits()
        fBGO_Xtr[0]                         = Xtr
        #BGO shower projection
        fBGO_ShowerAxis_Xproj_toBot_Reco[0]  = x_proj_rec_BGOBot
        fBGO_ShowerAxis_Yproj_toBot_Reco[0]  = y_proj_rec_BGOBot
        fBGO_ShowerAxis_Xproj_toTop_Reco[0]  = x_proj_rec_BGOTop
        fBGO_ShowerAxis_Yproj_toTop_Reco[0]  = y_proj_rec_BGOTop

        for i in xrange(0,2):
            fBGO_theta_phi_Err[i]       = bgorec.GetErrorsTrajectory2D()[i] # errors of direction of track, [0]: theta, [1]: phi

        for i in xrange(0,22):
            fBGO_lateralE_X[i]          = bgorec.GetLateralEnergyX()[i] # energy deposited on each column
            fBGO_lateralE_Y[i]          = bgorec.GetLateralEnergyY()[i] # energy deposited on each column

        fBGO_Chi2_XZ_YZ[0]       = bgorec.GetChi2XZ()
        fBGO_Chi2_XZ_YZ[1]       = bgorec.GetChi2YZ()
        fBGO_NDF_XZ_YZ[0]        = bgorec.GetNDFXZ()
        fBGO_NDF_XZ_YZ[1]        = bgorec.GetNDFYZ()
        fBGO_ReducedChi2[0]      = bgorec.GetReducedChi2()
        fBGO_CoGZ_XY[0]          = bgorec.GetZCogX() # energy-weighted Z coordinates of all X layers
        fBGO_CoGZ_XY[1]          = bgorec.GetZCogY() # energy-weighted Z coordinates of all Y layers

        fBGO_trackIP[0]          = bgorec.GetTrajectoryLocation2D().x()
        fBGO_trackIP[1]          = bgorec.GetTrajectoryLocation2D().y()
        fBGO_trackIP[2]          = bgorec.GetTrajectoryLocation2D().z()
        fBGO_intercept_XZ_err[0] = bgorec.GetInterceptXZ()
        fBGO_intercept_XZ_err[1] = bgorec.GetErrorsXZ(0) # [0]: intercept, [1]: slope
        fBGO_intercept_YZ_err[0] = bgorec.GetInterceptYZ()
        fBGO_intercept_YZ_err[1] = bgorec.GetErrorsYZ(0)
        fBGO_slope_XZ_err[0]     = bgorec.GetSlopeXZ()
        fBGO_slope_XZ_err[1]     = bgorec.GetErrorsXZ(1)
        fBGO_slope_YZ_err[0]     = bgorec.GetSlopeYZ()
        fBGO_slope_YZ_err[1]     = bgorec.GetErrorsYZ(1)

        ftime[0]                 = pev.pEvtHeader().GetSecond()
        ftimems[0]               = pev.pEvtHeader().GetMillisecond()
        flat[0]                  = latitude
        flong[0]                 = longitude

        for i in xrange(308):
            fBGO_Bar_Energy[i] = bgo_energy_array[i]
        #### MC 
        if opts.mc: 
            fMC_EnergyT[0]     = etot_truth
            fMC_theta[0]       = theta_truth*math.pi/180.
            fMC_phi[0]         = phi_truth*math.pi/180.
            fMC_stopZ[0]       = stopZ_parent
            fMC_stopX[0]       = stopX_parent
            fMC_stopY[0]       = stopY_parent
            fMC_ParID[0]       = parent_particleID
            fMC_Sec_N[0]       = n_Secondaries
            fMC_Ine_Depth[0]   = (stopZ_parent - 46) / math.cos(theta_truth*math.pi/180.)
            fMC_Ine_Vol[0]     = stopVol_index
        newtree.Fill()
    dmpch.Terminate() 
    
    print "All statistic:   ", h_energy[0].GetEntries()
    # for i in xrange(1, nselec_cut):
    #     percent = h_energy[i].GetEntries()/h_energy[0].GetEntries()*100 
    #     print cut_string[i], "  n events (all) :  " , h_energy[i].GetEntries() ,  "percent: ",    percent
    #     if (opts.mc):
    #         percent_good = h_energy_good[i].GetEntries()/h_energy_good[0].GetEntries()*100 
    #         print cut_string[i], "  n events (good):  " , h_energy_good[i].GetEntries() ,  "percent: ",    percent_good
    #         percent_bad = h_energy_bad[i].GetEntries()/h_energy_bad[0].GetEntries()*100 
    #         print cut_string[i], "  n events (bad) :  " , h_energy_bad[i].GetEntries() ,  "percent: ",    percent_bad
    print "Wrong ID for MC ",wrong_id
    print "Events not passint the new BGO-STK match ", ntrack_newsel

    print("Current directory before tree write and Cd: '{}'.\n".format(ROOT.gDirectory.GetName()))
    tf_skim.cd()
    print("Current directory before tree write: '{}'.\n".format(ROOT.gDirectory.GetName()))
    newtree.Write("",2) # ROOT.TObject.kOverwrite 2, ROOT.TObject.kWriteDelete 4
    print("Current directory after tree write: '{}'.\n".format(ROOT.gDirectory.GetName()))
    tf_skim.cd()
    print("Current directory after cd: '{}'.\n".format(ROOT.gDirectory.GetName()))
    h_bgo_projBot_before.Write()
    h_bgo_projBot_after.Write()
    h_bgo_projTop_before.Write()
    h_bgo_projTop_after.Write()
    h_bgo_EratioLay_tot_before.Write()
    h_bgo_EratioLay_tot_after.Write()
    h_bgo_lateralpos_before.Write()
    h_bgo_lateralpos_after.Write()
    h_deltaTheta_bgo_stk.Write()
    h_psd_chargeX.Write()
    h_psd_chargeY.Write()      
    h_psd_chargeX_corr.Write()
    h_psd_chargeY_corr.Write()
    h_psd_GlobalID.Write()
    h_psd_corr_ID512.Write()
    h_psd_corr_ID5504.Write()
    h_stk_to_psd.Write()
    h_psd_chargeY_before.Write()
    h_psd_chargeX_before.Write()
    h_psd_chargeY_after.Write()
    h_psd_chargeX_after.Write()
    for i      in xrange(0,nselec_cut): h_energy[i].Write()
    for iplane in xrange(0,nlayer_stk): h_stk_cluster_XvsY[iplane].Write()
    for ibgo   in xrange(0,nlayer_bgo): h_bgo_ene_lay[ibgo].Write()
    if opts.mc:
        h_mc_stopX_vs_Y.Write()
        h_mc_stopZ.Write()
        h_stopZ_good.Write()
        h_stopX_good.Write()
        h_stopY_good.Write()
        h_bgo_proj_good_Top.Write()
        h_bgo_proj_good_Bot.Write()
        h_deltaTheta_mc_bgo.Write()
        h_deltaTheta_mc_stk.Write()
        for i in xrange(0,nselec_cut): h_energy_good[i].Write()
        for i in xrange(0,nselec_cut): h_energy_bad[i].Write()
        for i in xrange(0,nselec_cut): h_energy_matrix[i].Write()
        for i in xrange(0,nselec_cut): h_energy_truth[i].Write()
        for i in xrange(0,nselec_cut): h_energy_truth_weight[i].Write()
        for i in xrange(0,nselec_cut): h_energy_weight[i].Write()
        for i in xrange(0,nselec_cut): h_energy_truth_theta[i].Write()
    if opts.data:
        h_terrestrial_lat_vs_long.Write()
    tf_skim.Close()

if __name__ == "__main__":
    main()
    print datetime.now()-start