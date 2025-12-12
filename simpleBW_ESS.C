#include <time.h>
#include "TMath.h"
#include "TMathBase.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "TFile.h"
#include "TString.h"
#include "TH1.h"
#include "TH2.h"
#include "TF1.h"
#include "TProfile.h"
#include "TProfile2D.h"
#include "TProfile3D.h"
#include "TRandom3.h"
#include "TMath.h"
#include "TGraphErrors.h"
#include "THnSparse.h"
#include "TLorentzVector.h"

double RadSys(double rads=0,double phis=0,double Rx=0);
double BosPhi(double phis=0,double Rx=0);
int  ReadWeight(char* InFileName);			 	//input from weight file

bool calcTypBF=true; //false;
bool calcTypCME=false;
bool calcTypCMW=false;
bool calcOnline=false;
const Double_t CenBins[] = {0.,5.,10.,20.,30.,40.,50.,60.,70.,80.,90.};
const double Eta_cuts[20] = {0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0};
const double Eta_lo[10] = {-1, -0.8, -0.6, -0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8};
const double Eta_up[10] = {-0.8, -0.6, -0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8, 1};

TProfile *p_v2_Ach_pos_etacut[20] = {0};
TProfile *p_v2_Ach_neg_etacut[20] = {0};

TH1D *hist_ach[20] = {0};

TProfile2D *get_p_v2_eta_pt_pos_1 = 0;
TProfile2D *get_p_v2_eta_pt_neg_1 = 0;
TProfile2D *get_p_v2_eta_pt_pos_2 = 0;
TProfile2D *get_p_v2_eta_pt_neg_2 = 0;
TProfile2D *get_p_v2_eta_pt_pos_3 = 0;
TProfile2D *get_p_v2_eta_pt_neg_3 = 0;
TProfile2D *get_p_v2_eta_pt_pos_4 = 0;
TProfile2D *get_p_v2_eta_pt_neg_4 = 0;
TProfile2D *get_p_v2_eta_pt_pos_5 = 0;
TProfile2D *get_p_v2_eta_pt_neg_5 = 0;

TProfile *get_p_v2_eta_pos_1 = 0;
TProfile *get_p_v2_eta_pos_2 = 0;
TProfile *get_p_v2_eta_pos_3 = 0;
TProfile *get_p_v2_eta_pos_4 = 0;
TProfile *get_p_v2_eta_pos_5 = 0;
TProfile *get_p_v2_eta_neg_1 = 0;
TProfile *get_p_v2_eta_neg_2 = 0;
TProfile *get_p_v2_eta_neg_3 = 0;
TProfile *get_p_v2_eta_neg_4 = 0;
TProfile *get_p_v2_eta_neg_5 = 0;

TProfile *get_p_v2_pt_pos_1 = 0;
TProfile *get_p_v2_pt_pos_2 = 0;
TProfile *get_p_v2_pt_pos_3 = 0;
TProfile *get_p_v2_pt_pos_4 = 0;
TProfile *get_p_v2_pt_pos_5 = 0;
TProfile *get_p_v2_pt_neg_1 = 0;
TProfile *get_p_v2_pt_neg_2 = 0;
TProfile *get_p_v2_pt_neg_3 = 0;
TProfile *get_p_v2_pt_neg_4 = 0;
TProfile *get_p_v2_pt_neg_5 = 0;

TProfile *get_p_v2_pt_bothin = 0;
TProfile *get_p_v2_pt_onein = 0;
TH1D * get_h_pt_bothin = 0;
TH1D * get_h_pt_onein = 0;

void simpleBW_ESS(int nEvt=1000000, Long64_t seed=1)
{ 
  //---------------------------
  // Paras preparation
  //---------------------------
  const double fMass = 0.1395; // Pion+/-

  const double pt_lo = 0.15;
  const double pt_up = 2;
  const int nHar = 2;
  const int mult_lo = 0;
  const int mult_up = 100000;

  double MeanNetChargeAsym;
  double RMSNetChargeAsym;
  const int order = 2;
  const int opt_pair = 0;
  if(order==1){
    MeanNetChargeAsym = 0;
    RMSNetChargeAsym = 0.03315;
  }
  else if(order==2){
    MeanNetChargeAsym = 0;
    RMSNetChargeAsym = 0.03315;    
  }
  
  time_t my_time;
  time(&my_time);
  cout<<"my time: "<<my_time<<endl;
  const float v2_averaged[9] = {0.03907, 0.03907, 0.03907, 0.03907,0.03907,0.03907,0.03907, 0.03907,0.03907};//This is mean TPC averaged
  const float v2_parent_averaged[9]={0.03907, 0.03907, 0.03907, 0.03907, 0.03907, 0.03907, 0.03907, 0.03907, 0.03907};//This is parent v2
  const float v2_miss_average = 0.03907;

  double fracLCC[8] = {0.706,0.624,0.58,0.56, 0.54, 0.48, 0.47,0.464}; // LCC fraction for only use LCC to explain Exp data.
  // double fracLCC[8] = {0.600,0.594,0.54,0.52, 0.49, 0.46, 0.45,0.444}; // LCC fraction for explainning exp data together with CMW/CME signal.
  TRandom3 *gRandom = new TRandom3(0);
  gRandom->SetSeed(my_time);//according to system time

  //eff of STAR 27 GeV
const float PP0[9] = {8.71218e-01,8.72933e-01,8.68838e-01,8.66543e-01,8.60677e-01,8.56335e-01,8.50640e-01,8.41993e-01,8.34163e-01};
const float PP1[9] = {1.23429e-01,1.23299e-01,1.22216e-01,1.21815e-01,1.24344e-01,1.26645e-01,1.27493e-01,1.28687e-01,1.30046e-01};
const float PP2[9] = {3.79632e+00,3.75484e+00,4.02690e+00,3.60593e+00,3.72778e+00,3.82028e+00,3.70317e+00,3.57753e+00,3.61064e+00};
  
  // BW para.
  double rho0Val[9] = {1.26163, 1.2666, 1.25422, 1.22602, 1.19576, 1.14848, 1.08652,0.9936,0.90};
  double rho0Err[9] = {0.010439,0.01011,0.01396,0.01366,0.01115,0.01017,0.009513,0.0114,0.0};
  // double rho2Val[9] = {0.0201526, 0.0319807, 0.0449495, 0.0588247, 0.068093, 0.0698467, 0.0651333,0.0561,0.0}; 
  // Lower rhon2 (old) --> cannot fit v2(Exp) exactly. But we still use the lower rhon2 with adding the CME/CMW signal.
//  double rho2Val[9] = {0.0538, 0.063, 0.11, 0.135, 0.15, 0.145, 0.121,0.115,0.0}; // Higher rhon2 to reach up to the v2 in Exp
//  double rho2Val[9] = {0.04, 0.04, 0.04, 0.04, 0.04, 0.04, 0.04,0.04,0.04}; // Higher rhon2 to reach up to the v2 in Exp
double rho2Val[9] = {0.015, 0.015, 0.015, 0.015, 0.015, 0.015, 0.015,0.015,0.015}; // Higher rhon2 to reach up to the v2 in Exp
//double rho2Val[9] = {0., 0., 0., 0., 0., 0., 0.,0.,0.};
//double rho2Val[9] = {0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3,0.3,0.3};
  double rho2Err[9] = {0.00087638,0.0014616,0.00294638,0.00364378,0.0032272, 0.0027959,0.00233696,0.00245, 0.0};
  double rho4Val[9] = {0.0220175, 0.0203032, 0.0187454, 0.0193533, 0.0200887, 0.0201813, 0.0195, 0.0195, 0.0};
  double rho4Err[9] = {0.0015084,0.00169984,0.00231554,0.00274814,0.00302617,0.00404366, 0.00404,0.004, 0.0};
  double RxVal[9]   = {9.56096, 9.33685, 9.05065, 8.72321, 8.44751, 8.2290, 8.07123, 7.862, 7.000}; // Ry=10.0fm fixed (default value) BW fit.
  double RxErr[9]   = {0.01183, 0.01850, 0.03768, 0.04764, 0.04423, 0.0429, 0.04033, 0.0616, 0.000};
  //rho3 set by hand because BW does not fit v3 simulataneously:
  Double_t rho3Val[9] = {0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05}; // Used same value for all cent. 
  Double_t rho3Err = 0.002; 

  //fraction of cmw signal
    double fCMWVal[10] = {0.00884383, 0.0120555, 0.0141554, 0.00919913, 0., 0.304849, 0.0331163, 0.0413417};
//  double fCMWVal[10] = {0.00884383, 0.0120555, 0.0141554, 0.00919913, 0.237261, 0.304849, 0.0331163, 0.0413417};
  // Multiplicity determination
  Double_t KinCutRatio[9] = {0.43507719, 0.43209614, 0.431945, 0.428783, 0.4336, 0.428906, 0.427373, 0.423507, 0.423523}; // Ratio = multi(after pt,eta cut) / multi(before pt,eta cut)
  Double_t mu5TeV[9] = {2205+74, 1791+61, 1290+50, 851+50, 583.3+20, 359.5+10, 222.9, 106.4+10, 49.07}; // Read raw multiplicity value from ALICE; Also supported by PRL 106, 032301 (2011) 
  // Double_t mu5TeV[9] = {2125, 1780, 1290, 841, 563.3, 350.5, 211, 96.4, 49.07}; // Tuned multiplicity for add CMW/CME signal
  Double_t gMultPre[9];
  for (int i=0; i<9; ++i) gMultPre[i] = mu5TeV[i] / KinCutRatio[i];   

  // NBD distribution of multiplicity
  Double_t NBDLow[9] = {1600, 1300, 900, 500, 400, 300, 0, 0, 0};
  Double_t NBDHigh[9] = {5000, 5000, 3000, 2000, 1200, 1000, 800, 0, 0}; // Low/High cut should be appropriate
  Double_t NStdDev[9] = {300, 300, 180, 124, 87, 63, 47, 28, 17}; // Read roughly from ALICE Pb-Pb 5TeV
  TF1* fNBD[9];
  for (int iCent = 0; iCent < 9; ++iCent){
      double N_Mean  = gMultPre[iCent]/(1.0+fracLCC[iCent]); //  Keep multiplicity to be around mu5TeV[iCent] in different fLCC
      double N_Sigma = TMath::Power(NStdDev[iCent], 2);
      double pNBD = N_Mean / N_Sigma;
      double rNBD = TMath::Power(N_Mean,2) / (N_Sigma - N_Mean);
      fNBD[iCent] = new TF1(Form("NBD%i", iCent),"TMath::Binomial([0]+x-1, x)*TMath::Power(1-[1], x)*TMath::Power([1], [0])", NBDLow[iCent], NBDHigh[iCent]);
      fNBD[iCent]->SetParameter(0, rNBD);
      fNBD[iCent]->SetParameter(1, pNBD);
  };

  // Boltz distribution for thermal
  TF1 *fBoltz1[9];
  double TempVal[9] = {50,50,50,50,50,50,50,50,50}; // MeV
//  double TempVal[9] = {91.3442,86.9569,84.7781,87.3677,91.6305,95.1377,98.1375,108.2,110}; // MeV
  double TempErr[9] = {3.5084, 3.49799, 4.8779, 4.7532, 3.8270, 3.3291, 2.8827, 3.2, 5.0};
  for(int i=0; i<9; i++) {
    TempVal[i] += 20;  // Tuned for v2 and CME observables
    // Note: TempVal is used together with the rhon2. Choos lower rhon2, we apply TempVal without "+=20";
    //           If choose higher rhon2, the TempVal should be added by "+=20".
    TempVal[i] = TempVal[i]/1000.0; // GeV
    TempErr[i] = TempErr[i]/1000.0;
    fBoltz1[i] = new TF1("Boltz1","x*TMath::Sqrt(x*x-[0]*[0])*TMath::Exp(-x/[1])",0.15,10);
    fBoltz1[i]->SetParameter(0,fMass);
    fBoltz1[i]->SetParameter(1,TempVal[i]);
    fBoltz1[i]->SetLineColor(2);
  }

  //----------------
  // QA hists
  //----------------
  TH2D* hXYEmisPoint = new TH2D("hXYEmisPoint","",100,-2,2,100,-2,2); // See charge distribution on XY
  TProfile2D* pChargeXYEmisPoint[10] = {NULL};
  pChargeXYEmisPoint[0] = new TProfile2D("pChargeXYEmisPoint0","",100,-2,2,100,-2,2); // raw
  pChargeXYEmisPoint[1] = new TProfile2D("pChargeXYEmisPoint1","",100,-2,2,100,-2,2); // cme1
  pChargeXYEmisPoint[2] = new TProfile2D("pChargeXYEmisPoint2","",100,-2,2,100,-2,2); // cme2
  pChargeXYEmisPoint[3] = new TProfile2D("pChargeXYEmisPoint3","",100,-2,2,100,-2,2); // cmw1
  pChargeXYEmisPoint[4] = new TProfile2D("pChargeXYEmisPoint4","",100,-2,2,100,-2,2); // cmw2
  pChargeXYEmisPoint[5] = new TProfile2D("pChargeXYEmisPoint5","",100,-2,2,100,-2,2); // cme1+cmw1
  pChargeXYEmisPoint[6] = new TProfile2D("pChargeXYEmisPoint6","",100,-2,2,100,-2,2); // cme1+cmw2
  pChargeXYEmisPoint[7] = new TProfile2D("pChargeXYEmisPoint7","",100,-2,2,100,-2,2); // cme2+cmw1
  pChargeXYEmisPoint[8] = new TProfile2D("pChargeXYEmisPoint8","",100,-2,2,100,-2,2); // cme2+cmw2
   
  TH1D     *fMultEvt[3]; // Multiplicity distribution
  fMultEvt[0]= new TH1D("fMult_AftLCC","fMult_AftLCC",1000,0, 5000);
  fMultEvt[1]= new TH1D("fMult_AftCME","fMult_AftCME",1000,0, 5000);
  fMultEvt[2]= new TH1D("fMult_AftCMW","fMult_AftCMW",1000,0, 5000);
  TH1D     *fLccCheck = new TH1D("fLccCheck","fLccCheck", 57,0, 1);
  TH2D     *fMultCheck = new TH2D("fMultCheck","fMultCheck", 200,0, 500, 200, 0, 2000);
  TH2D     * Hist_netChAsym_bin    = new TH2D("Hist_netChAsym_bin","Hist_netChAsym_bin",5,0.5,5.5,600,-1.5+0.0025,1.5+0.0025);
  TH2D     * Hist_netChAsym_Q2     = new TH2D("Hist_netChAsym_Q2","Hist_netChAsym_Q2",100,0,25, 50,-5,5);
  TProfile * p_netChAsym_Q2        = new TProfile("p_netChAsym_Q2","p_netChAsym_Q2",100,0,25, -5,5);
  TH1D* hAch = new TH1D("ach","",200,-1,1);
  TH1D* hPt    = new TH1D("pt","",100,0,7);
  TH1D* hPt_wgt    = new TH1D("pt_wgt","",100,0,7);
  TH1D* hEta  = new TH1D("eta","",100,-7,7);
  TH1D* hPhi  = new TH1D("phi","",100,-7,7);

  //-----------------------------------
  // Physics v2, pT spectrum 
  //-----------------------------------
  TProfile* v2ptPos[3];
  TProfile* v2ptNeg[3];
  TH1D*    hPtspecPos[3];
  TH1D*    hPtspecNeg[3];

  v2ptPos[0] = new TProfile("v2ptPos_AftLCC","",20,0,2);
  v2ptPos[1] = new TProfile("v2ptPos_AftCME","",20,0,2);
  v2ptPos[2] = new TProfile("v2ptPos_AftCMW","",20,0,2); 

  v2ptNeg[0] = new TProfile("v2ptNeg_AftLCC","",20,0,2);
  v2ptNeg[1] = new TProfile("v2ptNeg_AftCME","",20,0,2);
  v2ptNeg[2] = new TProfile("v2ptNeg_AftCMW","",20,0,2); 

  TProfile*  hV2IntPro = new TProfile("V2IntPro","V2IntPro",10,CenBins,"s"); hV2IntPro->Sumw2();

  double     fPtMin = 0.2;
  double     fPtMax = 5;

  double Eta_ESE_Cut = 1;

  double ach_etacut[20] = {0.};
 
  int            fNbinsPt =  50;
  double     fPtWd =  (double)(fPtMax - fPtMin)/fNbinsPt;
  hPtspecPos[0] = new TH1D("hPtspecPosPion_AftLCC", "", fNbinsPt, fPtMin, fPtMax);
  hPtspecPos[1] = new TH1D("hPtspecPosPion_AftCME", "", fNbinsPt, fPtMin, fPtMax);
  hPtspecPos[2] = new TH1D("hPtspecPosPion_AftCMW", "", fNbinsPt, fPtMin, fPtMax);
  hPtspecNeg[0] = new TH1D("hPtspecNegPion_AftLCC", "", fNbinsPt, fPtMin, fPtMax);
  hPtspecNeg[1] = new TH1D("hPtspecNegPion_AftCME", "", fNbinsPt, fPtMin, fPtMax);
  hPtspecNeg[2] = new TH1D("hPtspecNegPion_AftCMW", "", fNbinsPt, fPtMin, fPtMax);

  TString* histTitle;
  for(int i=0; i<20; i++)
  {
    histTitle = new TString("p_v2_Ach_pos_etacut_");
    *histTitle += i;
    p_v2_Ach_pos_etacut[i] = new TProfile(histTitle->Data(),histTitle->Data(),500, -0.5, 0.5);
    delete histTitle;
    histTitle = new TString("p_v2_Ach_neg_etacut_");
    *histTitle += i;
    p_v2_Ach_neg_etacut[i] = new TProfile(histTitle->Data(),histTitle->Data(),500, -0.5, 0.5);
    delete histTitle;
    histTitle = new TString("hist_ach");
    *histTitle += i;
    hist_ach[i] = new TH1D(histTitle->Data(),histTitle->Data(),200,-1,1);
    delete histTitle;
  }

  //----------------------------------------------
  // Physics CME, 3 particle correlator
  //----------------------------------------------
  TProfile * fCMEPro[2][3];
  TH1F     * fCMEHist[2][3];

  fCMEPro[0][0]  = new TProfile("fCMEProSS_AftLCC","fCMEProSS_AftLCC",10,CenBins,"s"); fCMEPro[0][0]->Sumw2();
  fCMEPro[1][0]  = new TProfile("fCMEProOS_AftLCC","fCMEProOS_AftLCC",10,CenBins,"s"); fCMEPro[1][0]->Sumw2();
  fCMEHist[0][0] = new TH1F("fCMEHistDdeltaSS_AftLCC","fCMEHistDdeltaSS_AftLCC",10,CenBins); fCMEHist[0][0]->Sumw2();
  fCMEHist[1][0] = new TH1F("fCMEHistDdeltaOS_AftLCC","fCMEHistDdeltaOS_AftLCC",10,CenBins); fCMEHist[1][0]->Sumw2();  

  fCMEPro[0][1]  = new TProfile("fCMEProSS_AftCME","fCMEProSS_AftCME",10,CenBins,"s"); fCMEPro[0][1]->Sumw2();
  fCMEPro[1][1]  = new TProfile("fCMEProOS_AftCME","fCMEProOS_AftCME",10,CenBins,"s"); fCMEPro[1][1]->Sumw2();
  fCMEHist[0][1] = new TH1F("fCMEHistDdeltaSS_AftCME","fCMEHistDdeltaSS_AftCME",10,CenBins); fCMEHist[0][1]->Sumw2();
  fCMEHist[1][1] = new TH1F("fCMEHistDdeltaOS_AftCME","fCMEHistDdeltaOS_AftCME",10,CenBins); fCMEHist[1][1]->Sumw2();  

  fCMEPro[0][2]  = new TProfile("fCMEProSS_AftCMW","fCMEProSS_AftCMW",10,CenBins,"s"); fCMEPro[0][2]->Sumw2();
  fCMEPro[1][2]  = new TProfile("fCMEProOS_AftCMW","fCMEProOS_AftCMW",10,CenBins,"s"); fCMEPro[1][2]->Sumw2();
  fCMEHist[0][2] = new TH1F("fCMEHistDdeltaSS_AftCMW","fCMEHistDdeltaSS_AftCMW",10,CenBins); fCMEHist[0][2]->Sumw2();
  fCMEHist[1][2] = new TH1F("fCMEHistDdeltaOS_AftCMW","fCMEHistDdeltaOS_AftCMW",10,CenBins); fCMEHist[1][2]->Sumw2();  

  //----------------------------------------------
  // Physics CME, 2 particle correlator
  //----------------------------------------------
  TProfile * fDnnPro[2][3];
  TH1F     * fDnnHist[2][3];

  fDnnPro[0][0] = new TProfile("fDnnProSS_AftLCC","fDnnProSS_AftLCC",10,CenBins,"s"); fDnnPro[0][0]->Sumw2();
  fDnnPro[1][0] = new TProfile("fDnnProOS_AftLCC","fDnnProOS_AftLCC",10,CenBins,"s"); fDnnPro[1][0]->Sumw2();
  fDnnHist[0][0] = new TH1F("fDnnHistSS_AftLCC","fDnnHistSS_AftLCC",10,CenBins); fDnnHist[0][0]->Sumw2();
  fDnnHist[1][0] = new TH1F("fDnnHistOS_AftLCC","fDnnHistOS_AftLCC",10,CenBins); fDnnHist[1][0]->Sumw2();

  fDnnPro[0][1]= new TProfile("fDnnProSS_AftCME","fDnnProSS_AftCME",10,CenBins,"s"); fDnnPro[0][1]->Sumw2();
  fDnnPro[1][1]= new TProfile("fDnnProOS_AftCME","fDnnProOS_AftCME",10,CenBins,"s"); fDnnPro[1][1]->Sumw2();
  fDnnHist[0][1] = new TH1F("fDnnHistSS_AftCME","fDnnHistSS_AftCME",10,CenBins); fDnnHist[0][1]->Sumw2();
  fDnnHist[1][1] = new TH1F("fDnnHistOS_AftCME","fDnnHistOS_AftCME",10,CenBins); fDnnHist[1][1]->Sumw2();

  fDnnPro[0][2] = new TProfile("fDnnProSS_AftCMW","fDnnProSS_AftCMW",10,CenBins,"s"); fDnnPro[0][2]->Sumw2();
  fDnnPro[1][2] = new TProfile("fDnnProOS_AftCMW","fDnnProOS_AftCMW",10,CenBins,"s"); fDnnPro[1][2]->Sumw2();
  fDnnHist[0][2] = new TH1F("fDnnHistSS_AftCMW","fDnnHistSS_AftCMW",10,CenBins); fDnnHist[0][2]->Sumw2();
  fDnnHist[1][2] = new TH1F("fDnnHistOS_AftCMW","fDnnHistOS_AftCMW",10,CenBins); fDnnHist[1][2]->Sumw2();

  //--------------------
  // Physics CMW
  //--------------------
  TProfile* pv2posAch = new TProfile("pv2posAch_AftLCC","",200,-0.5,0.5);;
  TProfile* pv2negAch = new TProfile("pv2negAch_AftLCC","",200,-0.5,0.5);;
  TProfile* pv2posAchLowPt = new TProfile("pv2posAchLowPt_AftLCC","",200,-0.5,0.5);;
  TProfile* pv2negAchLowPt = new TProfile("pv2negAchLowPt_AftLCC","",200,-0.5,0.5);;
  TProfile* pv2posAchLowPt_pbp = new TProfile("pv2posAchLowPt_AftLCC_pbp","",200,-0.5,0.5);;
  TProfile* pv2negAchLowPt_pbp = new TProfile("pv2negAchLowPt_AftLCC_pbp","",200,-0.5,0.5);;
  TProfile* pv2posAchLowPt_pbp_new = new TProfile("pv2posAchLowPt_AftLCC_pbp_new","",200,-0.5,0.5);;
  TProfile* pv2negAchLowPt_pbp_new = new TProfile("pv2negAchLowPt_AftLCC_pbp_new","",200,-0.5,0.5);;
  TProfile* pv2posAchLowPt_pbp_xone = new TProfile("pv2posAchLowPt_AftLCC_pbp_xone","",200,-0.5,0.5);;
  TProfile* pv2negAchLowPt_pbp_xone = new TProfile("pv2negAchLowPt_AftLCC_pbp_xone","",200,-0.5,0.5);;
  TProfile* pv2posAchNWgt = new TProfile("pv2posAch_AftLCCNWgt","",200,-0.5,0.5);;
  TProfile* pv2negAchNWgt = new TProfile("pv2negAch_AftLCCNWgt","",200,-0.5,0.5);;
  TProfile* pv2posAchLowPtNWgt = new TProfile("pv2posAchLowPt_AftLCCNWgt","",200,-0.5,0.5);;
  TProfile* pv2negAchLowPtNWgt = new TProfile("pv2negAchLowPt_AftLCCNWgt","",200,-0.5,0.5);;
  TProfile* pAch_nSwitchCMW = new TProfile("ach_nSwitchCMW","",200,-0.5,0.5); // Switch time depends on Ach  
  TProfile* pv2posAch_AftCMW = new TProfile("pv2posAch_AftCMW","",200,-0.5,0.5);
  TProfile* pv2negAch_AftCMW = new TProfile("pv2negAch_AftCMW","",200,-0.5,0.5);
  //----------------------------------
  // Physics Balance function
  //----------------------------------
  double EtaMax =1;
  double dEtaMin[4] = {0,0,0,0};
  double dEtaMax[4] = {2*EtaMax, 2*EtaMax, 2*EtaMax, 2*EtaMax};
  int Nbins[4] = {31,31,31,31};

  THnSparseD* cPP[3] = {NULL}; 
  THnSparseD* fPP[3] = {NULL};  // dim1: PP; dim2: PN; dim3: NP; dim4: NN;
  cPP[0] = new THnSparseD("cValBF_AftLCC","cValBF_AftLCC", 4, Nbins, dEtaMin, dEtaMax); cPP[0]->Sumw2();
  fPP[0]  = new THnSparseD("fValBF_AftLCC","fValBF_AftLCC", 4, Nbins, dEtaMin, dEtaMax);   fPP[0]->Sumw2();
  cPP[1] = new THnSparseD("cValBF_AftCME","cValBF_AftCME", 4, Nbins, dEtaMin, dEtaMax); cPP[1]->Sumw2();
  fPP[1]  = new THnSparseD("fValBF_AftCME","fValBF_AftCME", 4, Nbins, dEtaMin, dEtaMax);   fPP[1]->Sumw2();
  cPP[2] = new THnSparseD("cValBF_AftCMW","cValBF_AftCMW", 4, Nbins, dEtaMin, dEtaMax);cPP[2]->Sumw2();
  fPP[2]  = new THnSparseD("fValBF_AftCMW","fValBF_AftCMW", 4, Nbins, dEtaMin, dEtaMax);  fPP[2]->Sumw2();

  TH1D* BF0[3];
  BF0[0] = new TH1D("BalaFunc0_AftLCC","", 31, 0, 2*EtaMax);
  BF0[1] = new TH1D("BalaFunc0_AftCME","", 31, 0, 2*EtaMax);
  BF0[2] = new TH1D("BalaFunc0_AftCMW","", 31, 0, 2*EtaMax);

  TH1D* hTotEvtMQ = new TH1D("hTotEvtMQ", "", 10, 0, 10);
  hTotEvtMQ->GetXaxis()->SetBinLabel(1,"hTotEvtMQPos_AftLCC");
  hTotEvtMQ->GetXaxis()->SetBinLabel(2,"hTotEvtMQNeg_AftLCC");
  hTotEvtMQ->GetXaxis()->SetBinLabel(3,"hTotEvtMQPos_AftCME");
  hTotEvtMQ->GetXaxis()->SetBinLabel(4,"hTotEvtMQNeg_AftCME");
  hTotEvtMQ->GetXaxis()->SetBinLabel(5,"hTotEvtMQPos_AftCMW");
  hTotEvtMQ->GetXaxis()->SetBinLabel(6,"hTotEvtMQNeg_AftCMW");

  //----------------------------------
  // Physics CMW ESS
  //----------------------------------  
  TH1D* Hist_Q  = new TH1D("Hist_Q","Hist_Q",250,0,5);
  TH1D* Hist_Q2 = new TH1D("Hist_Q2","Hist_Q2",250,0,25);
  TH1D* Hist_Q2b = new TH1D("Hist_Q2b","Hist_Q2b",250,0,25);
  TH2D* Hist_RefMult_Q2 = new TH2D("Hist_RefMult_Q2","Hist_RefMult_Q2",250,0,25,500,0,500);
  TProfile *p_RefMult_Q2 = new TProfile("p_RefMult_Q2","p_RefMult_Q2",250,0,25,0,1000,"");
  TH1D* Hist_Q2_parent = new TH1D("Hist_Q2_parent","Q2 parent",500,0,50);
  TH2D* Hist_RefMult_Q2_parent = new TH2D("Hist_RefMult_Q2_parent","Hist_RefMult_Q2_parent",1000,0,100,1000,0,1000);
  TProfile* p_RefMult_parentQ2 = new TProfile("p_RefMult_parentQ2", "p_RefMult_parentQ2", 1000, 0, 100, 0, 1000, "");
  //TProfile *p_cos_Q2_parent = new TProfile("p_cos_Q2_parent","p_cos_Q2_parent",500,0,50,-1,1,"");
  TProfile *p_v2_Ach = new TProfile("p_v2_Ach","p_v2_Ach",300,-1.5+0.0025,1.5+0.0025, -100,100);
  TProfile *p_v2parent_Ach = new TProfile("p_v2parent_Ach","p_v2parent_Ach",300,-1.5+0.0025,1.5+0.0025, -100,100);
  TH2D *Hist_pt_pos_Ach = new TH2D("Hist_pt_pos_Ach","Hist_pt_pos_Ach",5,0.5,5.5,300,0,15);
  TH2D *Hist_pt_neg_Ach = new TH2D("Hist_pt_neg_Ach","Hist_pt_neg_Ach",5,0.5,5.5,300,0,15);
  TH2D *Hist_pt_pos_Ach_new = new TH2D("Hist_pt_pos_Ach_new","Hist_pt_pos_Ach_new",5,0.5,5.5,300,0,15);
  TH2D *Hist_pt_neg_Ach_new = new TH2D("Hist_pt_neg_Ach_new","Hist_pt_neg_Ach_new",5,0.5,5.5,300,0,15);
  TH2D *Hist_pt_pos_Ach_wgt = new TH2D("Hist_pt_pos_Ach_wgt","Hist_pt_pos_Ach_wgt",5,0.5,5.5,300,0,15);
  TH2D *Hist_pt_neg_Ach_wgt = new TH2D("Hist_pt_neg_Ach_wgt","Hist_pt_neg_Ach_wgt",5,0.5,5.5,300,0,15);
  TProfile2D *p_v2_pt_pos_Ach = new TProfile2D("p_v2_pt_pos_Ach","p_v2_pt_pos_Ach",5,0.5,5.5,100,0,5,-100,100);
  TProfile2D *p_v2_pt_neg_Ach = new TProfile2D("p_v2_pt_neg_Ach","p_v2_pt_neg_Ach",5,0.5,5.5,100,0,5,-100,100);
  TProfile2D *p_v2_pt_pos_Ach_new = new TProfile2D("p_v2_pt_pos_Ach_new","p_v2_pt_pos_Ach_new",5,0.5,5.5,100,0,5,-100,100);
  TProfile2D *p_v2_pt_neg_Ach_new = new TProfile2D("p_v2_pt_neg_Ach_new","p_v2_pt_neg_Ach_new",5,0.5,5.5,100,0,5,-100,100);
  TH2D *Hist_ach_full = new TH2D("Hist_ach_full","",100,-0.3,0.3,100,-0.3,0.3);
 
  TProfile2D *p_v2_pt_pos_Ach_afterwgt1 = new TProfile2D("p_v2_pt_pos_Ach_afterwgt1","p_v2_pt_pos_Ach_afterwgt1",5,0.5,5.5,100,0,5);
  TProfile2D *p_v2_pt_neg_Ach_afterwgt1 = new TProfile2D("p_v2_pt_neg_Ach_afterwgt1","p_v2_pt_neg_Ach_afterwgt1",5,0.5,5.5,100,0,5);
  TProfile2D *p_v2_pt_pos_Ach_afterwgt2 = new TProfile2D("p_v2_pt_pos_Ach_afterwgt2","p_v2_pt_pos_Ach_afterwgt2",5,0.5,5.5,100,0,5);
  TProfile2D *p_v2_pt_neg_Ach_afterwgt2 = new TProfile2D("p_v2_pt_neg_Ach_afterwgt2","p_v2_pt_neg_Ach_afterwgt2",5,0.5,5.5,100,0,5);
  TProfile2D *p_v2_pt_pos_Ach_afterwgt3 = new TProfile2D("p_v2_pt_pos_Ach_afterwgt3","p_v2_pt_pos_Ach_afterwgt3",5,0.5,5.5,100,0,5);
  TProfile2D *p_v2_pt_neg_Ach_afterwgt3 = new TProfile2D("p_v2_pt_neg_Ach_afterwgt3","p_v2_pt_neg_Ach_afterwgt3",5,0.5,5.5,100,0,5);
  TProfile2D *p_v2_pt_pos_Ach_afterwgt4 = new TProfile2D("p_v2_pt_pos_Ach_afterwgt4","p_v2_pt_pos_Ach_afterwgt4",5,0.5,5.5,100,0,5);
  TProfile2D *p_v2_pt_neg_Ach_afterwgt4 = new TProfile2D("p_v2_pt_neg_Ach_afterwgt4","p_v2_pt_neg_Ach_afterwgt4",5,0.5,5.5,100,0,5);

  TProfile2D *p_v2_pt_pos_Ach_afterwgtbothone1 = new TProfile2D("p_v2_pt_pos_Ach_afterwgtbothone1","p_v2_pt_pos_Ach_afterwgtbothone1",5,0.5,5.5,100,0,5);
  TProfile2D *p_v2_pt_neg_Ach_afterwgtbothone1 = new TProfile2D("p_v2_pt_neg_Ach_afterwgtbothone1","p_v2_pt_neg_Ach_afterwgtbothone1",5,0.5,5.5,100,0,5);
  TProfile2D *p_v2_pt_pos_Ach_afterwgtbothone2 = new TProfile2D("p_v2_pt_pos_Ach_afterwgtbothone2","p_v2_pt_pos_Ach_afterwgtbothone2",5,0.5,5.5,100,0,5);
  TProfile2D *p_v2_pt_neg_Ach_afterwgtbothone2 = new TProfile2D("p_v2_pt_neg_Ach_afterwgtbothone2","p_v2_pt_neg_Ach_afterwgtbothone2",5,0.5,5.5,100,0,5);
  TProfile2D *p_v2_pt_pos_Ach_afterwgtbothone3 = new TProfile2D("p_v2_pt_pos_Ach_afterwgtbothone3","p_v2_pt_pos_Ach_afterwgtbothone3",5,0.5,5.5,100,0,5);
  TProfile2D *p_v2_pt_neg_Ach_afterwgtbothone3 = new TProfile2D("p_v2_pt_neg_Ach_afterwgtbothone3","p_v2_pt_neg_Ach_afterwgtbothone3",5,0.5,5.5,100,0,5);

  TH1D* Hist_pairInvMass_os = new TH1D("Hist_pairInvMass_os","Hist_pairInvMass opposite",500,0,5);
  TH1D* Hist_pairInvMass_ss = new TH1D("Hist_pairInvMass_ss","Hist_pairInvMass same",500,0,5);

  TProfile2D *p_v2_eta_pt_pos_1 = new TProfile2D("p_v2_eta_pt_pos_1","p_v2_eta_pt_pos_1",100, -10., 10., 100,0.,5.);
  TProfile2D *p_v2_eta_pt_neg_1 = new TProfile2D("p_v2_eta_pt_neg_1","p_v2_eta_pt_neg_1",100, -10., 10.,100,0.,5.);
  TProfile2D *p_v2_eta_pt_pos_2 = new TProfile2D("p_v2_eta_pt_pos_2","p_v2_eta_pt_pos_2",100, -10., 10., 100,0.,5.);
  TProfile2D *p_v2_eta_pt_neg_2 = new TProfile2D("p_v2_eta_pt_neg_2","p_v2_eta_pt_neg_2",100, -10., 10.,100,0.,5.);
  TProfile2D *p_v2_eta_pt_pos_3 = new TProfile2D("p_v2_eta_pt_pos_3","p_v2_eta_pt_pos_3",100, -10., 10., 100,0.,5.);
  TProfile2D *p_v2_eta_pt_neg_3 = new TProfile2D("p_v2_eta_pt_neg_3","p_v2_eta_pt_neg_3",100, -10., 10.,100,0.,5.);
  TProfile2D *p_v2_eta_pt_pos_4 = new TProfile2D("p_v2_eta_pt_pos_4","p_v2_eta_pt_pos_4",100, -10., 10., 100,0.,5.);
  TProfile2D *p_v2_eta_pt_neg_4 = new TProfile2D("p_v2_eta_pt_neg_4","p_v2_eta_pt_neg_4",100, -10., 10.,100,0.,5.);
  TProfile2D *p_v2_eta_pt_pos_5 = new TProfile2D("p_v2_eta_pt_pos_5","p_v2_eta_pt_pos_5",100, -10., 10., 100,0.,5.);
  TProfile2D *p_v2_eta_pt_neg_5 = new TProfile2D("p_v2_eta_pt_neg_5","p_v2_eta_pt_neg_5",100, -10., 10.,100,0.,5.);

  TProfile2D *p_v2_eta_pt_pos = new TProfile2D("p_v2_eta_pt_pos","p_v2_eta_pt_pos",100, -10., 10., 100,0.,5.);
  TProfile2D *p_v2_eta_pt_neg = new TProfile2D("p_v2_eta_pt_neg","p_v2_eta_pt_neg",100, -10., 10.,100,0.,5.);

  TProfile * pt_eta = new TProfile("pt_eta", "pt_eta", 100, -5, 5, 0, 20);
  TProfile * mult_ach = new TProfile("mult_ach", "mult_ach", 10, -0.2, 0.2, 0, 600);
  TProfile * ptmean_ach = new TProfile("ptmean_ach", "ptmean_ach", 10, -0.2, 0.2, 0, 20);
  TProfile * etamean_ach = new TProfile("etamean_ach", "etamean_ach", 10, -0.2, 0.2, -1, 1);
  TProfile * multp_ach = new TProfile("multp_ach", "multp_ach", 10, -0.2, 0.2, 0, 600);
  TProfile * ptmeanp_ach = new TProfile("ptmeanp_ach", "ptmeanp_ach", 10, -0.2, 0.2, 0, 20);
  TProfile * etameanp_ach = new TProfile("etameanp_ach", "etameanp_ach", 10, -0.2, 0.2, -1, 1);
  TProfile * multn_ach = new TProfile("multp_ach", "multp_ach", 10, -0.2, 0.2, 0, 600);
  TProfile * ptmeann_ach = new TProfile("ptmeann_ach", "ptmeann_ach", 10, -0.2, 0.2, 0, 20);
  TProfile * etameann_ach = new TProfile("etameann_ach", "etameann_ach", 10, -0.2, 0.2, -1, 1);
  TProfile * v2_mult = new TProfile("v2_mult", "v2_mult", 600, 0, 600, -100, 100);
  TProfile * v2_mult_pbp = new TProfile("v2_mult_pbp", "v2_mult_pbp", 600, 0, 600, -100, 100);

  TH2D *Hist_dpt_deta = new TH2D("Hist_dpt_deta","Hist_dpt_deta",500,-2.5,2.5,500,-5,5);
  TProfile2D *p_v2_Q2_pt_pos_Ach1 = new TProfile2D("p_v2_Q2_pt_pos_Ach1","p_v2_Q2_pt_pos_Ach1",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_pt_pos_Ach1 = new TH2D("Hist_Q2_pt_pos_Ach1","Hist_Q2_pt_pos_Ach1",500,0,10,100,0,5);
  TProfile2D *p_v2_Q2parent_pt_pos_Ach1 = new TProfile2D("p_v2_Q2parent_pt_pos_Ach1","p_v2_Q2parent_pt_pos_Ach1",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_ptparent_pos_Ach1 = new TH2D("Hist_Q2_ptparent_pos_Ach1","Hist_Q2_ptparent_pos_Ach1",500,0,10,300,0,15);
  TProfile2D *p_v2parent_Q2_pt_pos_Ach1 = new TProfile2D("p_v2parent_Q2_pt_pos_Ach1","p_v2parent_Q2_pt_pos_Ach1",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_pt_pos_Ach1 = new TH2D("Hist_Q2parent_pt_pos_Ach1","Hist_Q2parent_pt_pos_Ach1",500,0,10,100,0,5);
  TProfile2D *p_v2parent_Q2parent_pt_pos_Ach1 = new TProfile2D("p_v2parent_Q2parent_pt_pos_Ach1","p_v2parent_Q2parent_pt_pos_Ach1",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_ptparent_pos_Ach1 = new TH2D("Hist_Q2parent_ptparent_pos_Ach1","Hist_Q2parent_ptparent_pos_Ach1",500,0,10,300,0,15);

  TProfile2D *p_v2_Q2_pt_neg_Ach1 = new TProfile2D("p_v2_Q2_pt_neg_Ach1","p_v2_Q2_pt_neg_Ach1",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_pt_neg_Ach1 = new TH2D("Hist_Q2_pt_neg_Ach1","Hist_Q2_pt_neg_Ach1",500,0,10,100,0,5);
  TProfile2D *p_v2_Q2parent_pt_neg_Ach1 = new TProfile2D("p_v2_Q2parent_pt_neg_Ach1","p_v2_Q2parent_pt_neg_Ach1",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_ptparent_neg_Ach1 = new TH2D("Hist_Q2_ptparent_neg_Ach1","Hist_Q2_ptparent_neg_Ach1",500,0,10,300,0,15);
  TProfile2D *p_v2parent_Q2_pt_neg_Ach1 = new TProfile2D("p_v2parent_Q2_pt_neg_Ach1","p_v2parent_Q2_pt_neg_Ach1",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_pt_neg_Ach1 = new TH2D("Hist_Q2parent_pt_neg_Ach1","Hist_Q2parent_pt_neg_Ach1",500,0,10,100,0,5);
  TProfile2D *p_v2parent_Q2parent_pt_neg_Ach1 = new TProfile2D("p_v2parent_Q2parent_pt_neg_Ach1","p_v2parent_Q2parent_pt_neg_Ach1",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_ptparent_neg_Ach1 = new TH2D("Hist_Q2parent_ptparent_neg_Ach1","Hist_Q2parent_ptparent_neg_Ach1",500,0,10,300,0,15);

  TProfile2D *p_v2_Q2_pt_pos_Ach2 = new TProfile2D("p_v2_Q2_pt_pos_Ach2","p_v2_Q2_pt_pos_Ach2",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_pt_pos_Ach2 = new TH2D("Hist_Q2_pt_pos_Ach2","Hist_Q2_pt_pos_Ach2",500,0,10,100,0,5);
  TProfile2D *p_v2_Q2parent_pt_pos_Ach2 = new TProfile2D("p_v2_Q2parent_pt_pos_Ach2","p_v2_Q2parent_pt_pos_Ach2",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_ptparent_pos_Ach2 = new TH2D("Hist_Q2_ptparent_pos_Ach2","Hist_Q2_ptparent_pos_Ach2",500,0,10,300,0,15);
  TProfile2D *p_v2parent_Q2_pt_pos_Ach2 = new TProfile2D("p_v2parent_Q2_pt_pos_Ach2","p_v2parent_Q2_pt_pos_Ach2",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_pt_pos_Ach2 = new TH2D("Hist_Q2parent_pt_pos_Ach2","Hist_Q2parent_pt_pos_Ach2",500,0,10,100,0,5);
  TProfile2D *p_v2parent_Q2parent_pt_pos_Ach2 = new TProfile2D("p_v2parent_Q2parent_pt_pos_Ach2","p_v2parent_Q2parent_pt_pos_Ach2",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_ptparent_pos_Ach2 = new TH2D("Hist_Q2parent_ptparent_pos_Ach2","Hist_Q2parent_ptparent_pos_Ach2",500,0,10,300,0,15);

  TProfile2D *p_v2_Q2_pt_neg_Ach2 = new TProfile2D("p_v2_Q2_pt_neg_Ach2","p_v2_Q2_pt_neg_Ach2",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_pt_neg_Ach2 = new TH2D("Hist_Q2_pt_neg_Ach2","Hist_Q2_pt_neg_Ach2",500,0,10,100,0,5);
  TProfile2D *p_v2_Q2parent_pt_neg_Ach2 = new TProfile2D("p_v2_Q2parent_pt_neg_Ach2","p_v2_Q2parent_pt_neg_Ach2",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_ptparent_neg_Ach2 = new TH2D("Hist_Q2_ptparent_neg_Ach2","Hist_Q2_ptparent_neg_Ach2",500,0,10,300,0,15);
  TProfile2D *p_v2parent_Q2_pt_neg_Ach2 = new TProfile2D("p_v2parent_Q2_pt_neg_Ach2","p_v2parent_Q2_pt_neg_Ach2",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_pt_neg_Ach2 = new TH2D("Hist_Q2parent_pt_neg_Ach2","Hist_Q2parent_pt_neg_Ach2",500,0,10,100,0,5);
  TProfile2D *p_v2parent_Q2parent_pt_neg_Ach2 = new TProfile2D("p_v2parent_Q2parent_pt_neg_Ach2","p_v2parent_Q2parent_pt_neg_Ach2",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_ptparent_neg_Ach2 = new TH2D("Hist_Q2parent_ptparent_neg_Ach2","Hist_Q2parent_ptparent_neg_Ach2",500,0,10,300,0,15);

  TProfile2D *p_v2_Q2_pt_pos_Ach3 = new TProfile2D("p_v2_Q2_pt_pos_Ach3","p_v2_Q2_pt_pos_Ach3",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_pt_pos_Ach3 = new TH2D("Hist_Q2_pt_pos_Ach3","Hist_Q2_pt_pos_Ach3",500,0,10,100,0,5);
  TProfile2D *p_v2_Q2parent_pt_pos_Ach3 = new TProfile2D("p_v2_Q2parent_pt_pos_Ach3","p_v2_Q2parent_pt_pos_Ach3",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_ptparent_pos_Ach3 = new TH2D("Hist_Q2_ptparent_pos_Ach3","Hist_Q2_ptparent_pos_Ach3",500,0,10,300,0,15);
  TProfile2D *p_v2parent_Q2_pt_pos_Ach3 = new TProfile2D("p_v2parent_Q2_pt_pos_Ach3","p_v2parent_Q2_pt_pos_Ach3",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_pt_pos_Ach3 = new TH2D("Hist_Q2parent_pt_pos_Ach3","Hist_Q2parent_pt_pos_Ach3",500,0,10,100,0,5);
  TProfile2D *p_v2parent_Q2parent_pt_pos_Ach3 = new TProfile2D("p_v2parent_Q2parent_pt_pos_Ach3","p_v2parent_Q2parent_pt_pos_Ach3",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_ptparent_pos_Ach3 = new TH2D("Hist_Q2parent_ptparent_pos_Ach3","Hist_Q2parent_ptparent_pos_Ach3",500,0,10,300,0,15);

  TProfile2D *p_v2_Q2_pt_neg_Ach3 = new TProfile2D("p_v2_Q2_pt_neg_Ach3","p_v2_Q2_pt_neg_Ach3",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_pt_neg_Ach3 = new TH2D("Hist_Q2_pt_neg_Ach3","Hist_Q2_pt_neg_Ach3",500,0,10,100,0,5);
  TProfile2D *p_v2_Q2parent_pt_neg_Ach3 = new TProfile2D("p_v2_Q2parent_pt_neg_Ach3","p_v2_Q2parent_pt_neg_Ach3",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_ptparent_neg_Ach3 = new TH2D("Hist_Q2_ptparent_neg_Ach3","Hist_Q2_ptparent_neg_Ach3",500,0,10,300,0,15);
  TProfile2D *p_v2parent_Q2_pt_neg_Ach3 = new TProfile2D("p_v2parent_Q2_pt_neg_Ach3","p_v2parent_Q2_pt_neg_Ach3",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_pt_neg_Ach3 = new TH2D("Hist_Q2parent_pt_neg_Ach3","Hist_Q2parent_pt_neg_Ach3",500,0,10,100,0,5);
  TProfile2D *p_v2parent_Q2parent_pt_neg_Ach3 = new TProfile2D("p_v2parent_Q2parent_pt_neg_Ach3","p_v2parent_Q2parent_pt_neg_Ach3",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_ptparent_neg_Ach3 = new TH2D("Hist_Q2parent_ptparent_neg_Ach3","Hist_Q2parent_ptparent_neg_Ach3",500,0,10,300,0,15);

  TProfile2D *p_v2_Q2_pt_pos_Ach4 = new TProfile2D("p_v2_Q2_pt_pos_Ach4","p_v2_Q2_pt_pos_Ach4",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_pt_pos_Ach4 = new TH2D("Hist_Q2_pt_pos_Ach4","Hist_Q2_pt_pos_Ach4",500,0,10,100,0,5);
  TProfile2D *p_v2_Q2parent_pt_pos_Ach4 = new TProfile2D("p_v2_Q2parent_pt_pos_Ach4","p_v2_Q2parent_pt_pos_Ach4",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_ptparent_pos_Ach4 = new TH2D("Hist_Q2_ptparent_pos_Ach4","Hist_Q2_ptparent_pos_Ach4",500,0,10,300,0,15);
  TProfile2D *p_v2parent_Q2_pt_pos_Ach4 = new TProfile2D("p_v2parent_Q2_pt_pos_Ach4","p_v2parent_Q2_pt_pos_Ach4",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_pt_pos_Ach4 = new TH2D("Hist_Q2parent_pt_pos_Ach4","Hist_Q2parent_pt_pos_Ach4",500,0,10,100,0,5);
  TProfile2D *p_v2parent_Q2parent_pt_pos_Ach4 = new TProfile2D("p_v2parent_Q2parent_pt_pos_Ach4","p_v2parent_Q2parent_pt_pos_Ach4",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_ptparent_pos_Ach4 = new TH2D("Hist_Q2parent_ptparent_pos_Ach4","Hist_Q2parent_ptparent_pos_Ach4",500,0,10,300,0,15);

  TProfile2D *p_v2_Q2_pt_neg_Ach4 = new TProfile2D("p_v2_Q2_pt_neg_Ach4","p_v2_Q2_pt_neg_Ach4",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_pt_neg_Ach4 = new TH2D("Hist_Q2_pt_neg_Ach4","Hist_Q2_pt_neg_Ach4",500,0,10,100,0,5);
  TProfile2D *p_v2_Q2parent_pt_neg_Ach4 = new TProfile2D("p_v2_Q2parent_pt_neg_Ach4","p_v2_Q2parent_pt_neg_Ach4",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_ptparent_neg_Ach4 = new TH2D("Hist_Q2_ptparent_neg_Ach4","Hist_Q2_ptparent_neg_Ach4",500,0,10,300,0,15);
  TProfile2D *p_v2parent_Q2_pt_neg_Ach4 = new TProfile2D("p_v2parent_Q2_pt_neg_Ach4","p_v2parent_Q2_pt_neg_Ach4",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_pt_neg_Ach4 = new TH2D("Hist_Q2parent_pt_neg_Ach4","Hist_Q2parent_pt_neg_Ach4",500,0,10,100,0,5);
  TProfile2D *p_v2parent_Q2parent_pt_neg_Ach4 = new TProfile2D("p_v2parent_Q2parent_pt_neg_Ach4","p_v2parent_Q2parent_pt_neg_Ach4",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_ptparent_neg_Ach4 = new TH2D("Hist_Q2parent_ptparent_neg_Ach4","Hist_Q2parent_ptparent_neg_Ach4",500,0,10,300,0,15);

  TProfile2D *p_v2_Q2_pt_pos_Ach5 = new TProfile2D("p_v2_Q2_pt_pos_Ach5","p_v2_Q2_pt_pos_Ach5",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_pt_pos_Ach5 = new TH2D("Hist_Q2_pt_pos_Ach5","Hist_Q2_pt_pos_Ach5",500,0,10,100,0,5);
  TProfile2D *p_v2_Q2parent_pt_pos_Ach5 = new TProfile2D("p_v2_Q2parent_pt_pos_Ach5","p_v2_Q2parent_pt_pos_Ach5",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_ptparent_pos_Ach5 = new TH2D("Hist_Q2_ptparent_pos_Ach5","Hist_Q2_ptparent_pos_Ach5",500,0,10,300,0,15);
  TProfile2D *p_v2parent_Q2_pt_pos_Ach5 = new TProfile2D("p_v2parent_Q2_pt_pos_Ach5","p_v2parent_Q2_pt_pos_Ach5",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_pt_pos_Ach5 = new TH2D("Hist_Q2parent_pt_pos_Ach5","Hist_Q2parent_pt_pos_Ach5",500,0,10,100,0,5);
  TProfile2D *p_v2parent_Q2parent_pt_pos_Ach5 = new TProfile2D("p_v2parent_Q2parent_pt_pos_Ach5","p_v2parent_Q2parent_pt_pos_Ach5",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_ptparent_pos_Ach5 = new TH2D("Hist_Q2parent_ptparent_pos_Ach5","Hist_Q2parent_ptparent_pos_Ach5",500,0,10,300,0,15);

  TProfile2D *p_v2_Q2_pt_neg_Ach5 = new TProfile2D("p_v2_Q2_pt_neg_Ach5","p_v2_Q2_pt_neg_Ach5",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_pt_neg_Ach5 = new TH2D("Hist_Q2_pt_neg_Ach5","Hist_Q2_pt_neg_Ach5",500,0,10,100,0,5);
  TProfile2D *p_v2_Q2parent_pt_neg_Ach5 = new TProfile2D("p_v2_Q2parent_pt_neg_Ach5","p_v2_Q2parent_pt_neg_Ach5",500,0,10,100,0,5,-100,100);
  TH2D *Hist_Q2_ptparent_neg_Ach5 = new TH2D("Hist_Q2_ptparent_neg_Ach5","Hist_Q2_ptparent_neg_Ach5",500,0,10,300,0,15);
  TProfile2D *p_v2parent_Q2_pt_neg_Ach5 = new TProfile2D("p_v2parent_Q2_pt_neg_Ach5","p_v2parent_Q2_pt_neg_Ach5",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_pt_neg_Ach5 = new TH2D("Hist_Q2parent_pt_neg_Ach5","Hist_Q2parent_pt_neg_Ach5",500,0,10,100,0,5);
  TProfile2D *p_v2parent_Q2parent_pt_neg_Ach5 = new TProfile2D("p_v2parent_Q2parent_pt_neg_Ach5","p_v2parent_Q2parent_pt_neg_Ach5",500,0,10,300,0,15,-100,100);
  TH2D *Hist_Q2parent_ptparent_neg_Ach5 = new TH2D("Hist_Q2parent_ptparent_neg_Ach5","Hist_Q2parent_ptparent_neg_Ach5",500,0,10,300,0,15);

  TProfile *Hist_v2parent_eta = new TProfile("Hist_v2parent_eta","Hist_v2parent_eta",100,-5,5,-100,100,"");  
  TProfile *Hist_v2parent_pt = new TProfile("Hist_v2parent_pt","v2 parent ",50,0,5,-100,100,"");
  TProfile *Hist_v2_eta = new TProfile("Hist_v2_eta","Hist_v2_eta",100,-5,5,-100,100,"");  
  TProfile *Hist_v2_pt = new TProfile("Hist_v2_pt","v2 ",50,0,5,-100,100,"");
  TH1D *Hist_Phi_TPC_east = new TH1D("Hist_Phi_TPC_east", "Hist_Phi_TPC_east", 200, -2.*3.14, 2*3.14);
  TH1D *Hist_Phi_TPC_west = new TH1D("Hist_Phi_TPC_west", "Hist_Phi_TPC_west", 200, -2.*3.14, 2*3.14);
  TH1D *Hist_Phi_EPD_east = new TH1D("Hist_Phi_EPD_east", "Hist_Phi_EPD_east", 200, -2.*3.14, 2*3.14);
  TH1D *Hist_Phi_EPD_west = new TH1D("Hist_Phi_EPD_west", "Hist_Phi_EPD_west", 200, -2.*3.14, 2*3.14);
  TH1D* Hist_parentv2 = new TH1D("Hist_parentv2","Hist_parentv2",200,-100,100);
  TProfile *p_v2_Q2parent_pbp = new TProfile("p_v2_Q2parent_pbp","p_v2_Q2parent_pbp",500,0,10,-100,100,"");
  TProfile *p_v2_Q2_pbp = new TProfile("p_v2_Q2_pbp","p_v2_Q2_pbp",500,0,10,-100,100,"");
  TProfile *p_v2_EPD_Q2_pbp = new TProfile("p_v2_EPD_Q2_pbp","p_v2_EPD_Q2_pbp",500,0,10,-100,100,"");
  TProfile *p_v2_TPC_Q2_pbp = new TProfile("p_v2_TPC_Q2_pbp","p_v2_TPC_Q2_pbp",500,0,10,-100,100,"");
  TProfile *p_v2_Q2b_pbp = new TProfile("p_v2_Q2b_pbp","p_v2_Q2b_pbp",500,0,10,-100,100,"");
  TProfile *p_v2_Q2 = new TProfile("p_v2_Q2","p_v2_Q2",500,0,10,-100,100,"");
  TProfile *p_v2_EPD_Q2 = new TProfile("p_v2_EPD_Q2","p_v2_EPD_Q2",500,0,10,-100,100,"");
  TProfile *p_v2_TPC_Q2 = new TProfile("p_v2_TPC_Q2","p_v2_TPC_Q2",500,0,10,-100,100,"");

  TProfile *p_v2parent_Q2parent_pbp = new TProfile("p_v2parent_Q2parent_pbp","p_v2parent_Q2parent_pbp",500,0,10,-100,100,"");
  TProfile *p_v2parent_Q2_pbp = new TProfile("p_v2parent_Q2_pbp","p_v2parent_Q2_pbp",500,0,10,-100,100,"");
  TH1D *h_pt_one = new TH1D("h_pt_one", "h_pt_one", 100,0,5);
  TH1D *h_pt_both = new TH1D("h_pt_both", "h_pt_both", 100,0,5);
  TProfile *p_v2_pt_one = new TProfile("p_v2_pt_one", "p_v2_pt_one", 100,0,5,-100,100);
  TProfile *p_v2_pt_both = new TProfile("p_v2_pt_both", "p_v2_pt_both", 100,0,5,-100,100);
  TProfile *p_v2_pt_miss = new TProfile("p_v2_pt_miss", "p_v2_pt_miss", 100,0,5,-100,100);  
  TProfile *p_v2_eta_one = new TProfile("p_v2_eta_one", "p_v2_eta_one", 100,-5,5,-100,100);
  TProfile *p_v2_eta_both = new TProfile("p_v2_eta_both", "p_v2_eta_both", 100,-5,5,-100,100);
  TProfile *p_v2_eta_miss = new TProfile("p_v2_eta_miss", "p_v2_eta_miss", 100,-5,5,-100,100); 
  
  TProfile2D *p_v2_eta_pt_one = new TProfile2D("p_v2_eta_pt_one", "p_v2_eta_pt_one", 100,-5,5,100,0,2,-100,100);
  TProfile2D *p_v2_eta_pt_both = new TProfile2D("p_v2_eta_pt_both", "p_v2_eta_pt_both", 100,-5,5,100,0,2,-100,100);
  TH2D *hist_eta_pt_one = new TH2D("hist_eta_pt_one", "hist_eta_pt_one", 100,-5,5,100,0,2);
  TH2D *hist_eta_pt_both = new TH2D("hist_eta_pt_both", "hist_eta_pt_both", 100,-5,5,100,0,2);

  TProfile *rhs = new TProfile("rhs","rhs",91,-1,1,-100,100);
  TProfile *rhs1 = new TProfile("rhs1","rhs1",91,-1,1,-100,100);
  TProfile *v2_onep_Ach = new TProfile("v2_onep_Ach","",91,-1,1,-100,100);
  TProfile *v2_onen_Ach = new TProfile("v2_onen_Ach","",91,-1,1,-100,100);
  TProfile *v2_both_Ach = new TProfile("v2_both_Ach","",91,-1,1,-100,100);
  TProfile *v2_one_Ach = new TProfile("v2_one_Ach","",91,-1,1,-100,100);
  TProfile *mult_both_Ach = new TProfile("mult_both_Ach", "", 91,-1,1,-100,100);
  TProfile *mult_a_Ach = new TProfile("mult_a_Ach", "", 91,-1,1,-100,100);
  TProfile *mult_maboth_Ach = new TProfile("mult_maboth_Ach", "", 91,-1,1,-100,100);
  TProfile *dv2_both_Ach = new TProfile("dv2_both_Ach","",91,-1,1,-100,100);
  TProfile *meanv2_v2a = new TProfile("meanv2_v2a", "meanv2_v2a", 200, -100,100,-100,100);
  TProfile *meanv2_v2b = new TProfile("meanv2_v2b", "meanv2_v2b", 200, -100,100,-100,100);
  TProfile *v2a_v2b = new TProfile("v2a_v2b", "v2a_v2b", 200, -100,100,-100,100);
  TProfile *v2b_v2a = new TProfile("v2b_v2a", "v2b_v2a", 200, -100,100,-100,100);
  TH2D *hist_v2a_v2b = new TH2D("hist_v2a_v2b", "hist_v2a_v2b", 200, -100,100,200,-100,100);
  TProfile *dptab_dv2ab = new TProfile("dptab_dv2ab", "dptab_dv2ab", 200, -100,100,-100,100);
  TH2D *Hist_dptab_dv2ab = new TH2D("hist_dptab_dv2ab", "hist_dptab_dv2ab", 200, -100,100,200,-10,10);
  TProfile *v2a_q2out = new TProfile("v2a_q2out", "v2a_q2out", 100,0,10,-100,100);
  TProfile *v2b_q2out = new TProfile("v2b_q2out", "v2b_q2out", 100,0,10,-100,100);
  TProfile *meanv2_q2out = new TProfile("meanv2_q2out", "meanv2_q2out", 100,0,10,-100,100);
  TProfile *meanv2mvb_q2out = new TProfile("meanv2mvb_q2out", "meanv2mvb_q2out", 100,0,10,-100,100);
  TProfile *meanv2parent_q2out = new TProfile("meanv2parent_q2out", "meanv2parent_q2out", 100,0,10,-100,100);
  TProfile *v2a_q2in = new TProfile("v2a_q2in", "v2a_q2in", 100,0,10,-100,100);
  TProfile *v2b_q2in = new TProfile("v2b_q2in", "v2b_q2in", 100,0,10,-100,100);
  TProfile *meanv2_q2in = new TProfile("meanv2_q2in", "meanv2_q2in", 100,0,10,-100,100);
  TProfile *meanv2mvb_q2in = new TProfile("meanv2mvb_q2in", "meanv2mvb_q2in", 100,0,10,-100,100);
  TProfile *meanv2parent_q2in = new TProfile("meanv2parent_q2in", "meanv2parent_q2in", 100,0,10,-100,100);

  TProfile *meanv2parent_q2parent = new TProfile("meanv2parent_q2parent","", 100,0,10,-100,100);
  TProfile *meanv2_q2parent = new TProfile("meanv2_q2parent","", 100,0,10,-100,100);
  TProfile *meanv2parentmvb_q2out = new TProfile("meanv2parentmvb_q2out","", 100,0,10,-100,100);
  TProfile *meanv2parentmvb_q2in = new TProfile("meanv2parentmvb_q2in","", 100,0,10,-100,100);
  TProfile *meanv2parentmvb_q2parent = new TProfile("meanv2parentmvb_q2parent","", 100,0,10,-100,100);
  TProfile *meanv2mvb_q2parent = new TProfile("meanv2mvb_q2parent","", 100,0,10,-100,100);

  TProfile *meanptparent_q2parent = new TProfile("meanptparent_q2parent","", 100,0,10,0,100);
  TProfile *meanpt_q2parent = new TProfile("meanpt_q2parent","", 100,0,10,0,100);
  TProfile *meanptparent_q2 = new TProfile("meanptparent_q2","", 100,0,10,0,100);
  TProfile *meanpt_q2 = new TProfile("meanpt_q2","", 100,0,10,0,100);
  TProfile *meanptmptb_q2parent = new TProfile("meanptmptb_q2parent","", 100,0,10,0,100);
  TProfile *meanptmptb_q2 = new TProfile("meanptmptb_q2","", 100,0,10,100,100);
 
  TProfile *mult_etacut = new TProfile("mult_etacut", "mult_etacut", 20, -0.5,19.5); 
  TProfile *numCMW_etacut = new TProfile("numCMW_etacut", "numCMW_etacut", 20, -0.5,19.5);
  TProfile *fracCMW_etacut = new TProfile("fracCMW_etacut", "fracCMW_etacut", 20, -0.5,19.5);
	
  TProfile2D *p_v2_rho2_Rx = new TProfile2D("p_v2_rho2_Rx", "p_v2_rho2_Rx", 100, -0.01,0.02, 100, 0.5, 1.1);
  TProfile2D *p_v2_rho2_Rx_pbp = new TProfile2D("p_v2_rho2_Rx_pbp", "p_v2_rho2_Rx_pbp", 100, -0.01,0.02, 100, 0.5, 1.1);

  TH1D *hMult = new TH1D("hMult","hMult",1000,-0.5,999.5);
  TProfile *Hist_cos = new TProfile("Hist_cos","Hist_cos",3,0.5,3.5,-1,1,"");
  TProfile *Hist_cos_Ach = new TProfile("Hist_cos_Ach","Hist_cos_Ach",20,0.5,20.5,-1,1);
  TProfile *p_netChAsym_cos     = new TProfile("p_netChAsym_cos","p_netChAsym_cos",300,-1.5+0.0025,1.5+0.0025, -1,1);
  TProfile *p_cos_Q2 = new TProfile("p_cos_Q2","p_cos_Q2",500,0,10,-1,1,"");
  TProfile *p_cos_EPD_Q2 = new TProfile("p_cos_EPD_Q2","p_cos_EPD_Q2",500,0,10,-1,1,"");
  TProfile *p_cos_Q2_Ach1 = new TProfile("p_cos_Q2_Ach1","p_cos_Q2_Ach1",500,0,10,-1,1,"");
  TProfile *p_cos_EPD_Q2_Ach1 = new TProfile("p_cos_EPD_Q2_Ach1","p_cos_EPD_Q2_Ach1",500,0,10,-1,1,"");
  TProfile *p_cos_Q2_Ach2 = new TProfile("p_cos_Q2_Ach2","p_cos_Q2_Ach2",500,0,10,-1,1,"");
  TProfile *p_cos_EPD_Q2_Ach2 = new TProfile("p_cos_EPD_Q2_Ach2","p_cos_EPD_Q2_Ach2",500,0,10,-1,1,"");
  TProfile *p_cos_Q2_Ach3 = new TProfile("p_cos_Q2_Ach3","p_cos_Q2_Ach3",500,0,10,-1,1,"");
  TProfile *p_cos_EPD_Q2_Ach3 = new TProfile("p_cos_EPD_Q2_Ach3","p_cos_EPD_Q2_Ach3",500,0,10,-1,1,"");
  TProfile *p_cos_Q2_Ach4 = new TProfile("p_cos_Q2_Ach4","p_cos_Q2_Ach4",500,0,10,-1,1,"");
  TProfile *p_cos_EPD_Q2_Ach4 = new TProfile("p_cos_EPD_Q2_Ach4","p_cos_EPD_Q2_Ach4",500,0,10,-1,1,"");
  TProfile *p_cos_Q2_Ach5 = new TProfile("p_cos_Q2_Ach5","p_cos_Q2_Ach5",500,0,10,-1,1,"");
  TProfile *p_cos_EPD_Q2_Ach5 = new TProfile("p_cos_EPD_Q2_Ach5","p_cos_EPD_Q2_Ach5",500,0,10,-1,1,"");

  TProfile *p_cos_Q2_parent = new TProfile("p_cos_Q2_parent_parent","p_cos_Q2_parent_parent",500,0,10,-1,1,"");
  TProfile *p_cos_EPD_Q2_parent = new TProfile("p_cos_EPD_Q2_parent","p_cos_EPD_Q2_parent",500,0,10,-1,1,"");
  TProfile *p_cos_Q2_parent_Ach1 = new TProfile("p_cos_Q2_parent_Ach1","p_cos_Q2_parent_Ach1",500,0,10,-1,1,"");
  TProfile *p_cos_EPD_Q2_parent_Ach1 = new TProfile("p_cos_EPD_Q2_parent_Ach1","p_cos_EPD_Q2_parent_Ach1",500,0,10,-1,1,"");
  TProfile *p_cos_Q2_parent_Ach2 = new TProfile("p_cos_Q2_parent_Ach2","p_cos_Q2_parent_Ach2",500,0,10,-1,1,"");
  TProfile *p_cos_EPD_Q2_parent_Ach2 = new TProfile("p_cos_EPD_Q2_parent_Ach2","p_cos_EPD_Q2_parent_Ach2",500,0,10,-1,1,"");
  TProfile *p_cos_Q2_parent_Ach3 = new TProfile("p_cos_Q2_parent_Ach3","p_cos_Q2_parent_Ach3",500,0,10,-1,1,"");
  TProfile *p_cos_EPD_Q2_parent_Ach3 = new TProfile("p_cos_EPD_Q2_parent_Ach3","p_cos_EPD_Q2_parent_Ach3",500,0,10,-1,1,"");
  TProfile *p_cos_Q2_parent_Ach4 = new TProfile("p_cos_Q2_parent_Ach4","p_cos_Q2_parent_Ach4",500,0,10,-1,1,"");
  TProfile *p_cos_EPD_Q2_parent_Ach4 = new TProfile("p_cos_EPD_Q2_parent_Ach4","p_cos_EPD_Q2_parent_Ach4",500,0,10,-1,1,"");
  TProfile *p_cos_Q2_parent_Ach5 = new TProfile("p_cos_Q2_parent_Ach5","p_cos_Q2_parent_Ach5",500,0,10,-1,1,"");
  TProfile *p_cos_EPD_Q2_parent_Ach5 = new TProfile("p_cos_EPD_Q2_parent_Ach5","p_cos_EPD_Q2_parent_Ach5",500,0,10,-1,1,"");

  //cme observables
  TProfile   *p_parity = new TProfile("p_parity", "p_parity", 4, 0.5, 4.5);
  TProfile   *p_delta = new TProfile("p_delta", "p_delta", 4, 0.5, 4.5);
  TProfile   *p_parityb_beforeCMW = new TProfile("p_parityb_beforeCMW", "p_parityb_beforeCMW", 4, 0.5, 4.5);
  TProfile   *p_deltab_beforeCMW = new TProfile("p_deltab_beforeCMW", "p_deltab_beforeCMW", 4, 0.5, 4.5);
  TProfile   *p_parityb = new TProfile("p_parityb", "p_parityb", 4, 0.5, 4.5);
  TProfile   *p_deltab = new TProfile("p_deltab", "p_deltab", 4, 0.5, 4.5);
  TProfile   *p_v1v1 = new TProfile("p_v1v1", "p_v1v1", 4, 0.5, 4.5);
  TProfile   *p_a1a1 = new TProfile("p_a1a1", "p_a1a1", 4, 0.5, 4.5);
  TProfile2D *p_parity_q2 = new TProfile2D("p_parity_q2", "p_parity_q2", 4, 0.5, 4.5, 500, 0, 10);
  TProfile2D *p_delta_q2 = new TProfile2D("p_delta_q2", "p_delta_q2", 4, 0.5, 4.5, 500, 0, 10);
  TProfile2D *p_v1v1_q2 = new TProfile2D("p_v1v1_q2", "p_v1v1_q2", 4, 0.5, 4.5, 500, 0, 10);
  TProfile2D *p_a1a1_q2 = new TProfile2D("p_a1a1_q2", "p_a1a1_q2", 4, 0.5, 4.5, 500, 0, 10);
  TProfile2D *p_parity_q2parent = new TProfile2D("p_parity_q2parent", "p_parity_q2parent", 4, 0.5, 4.5, 500, 0, 10);
  TProfile2D *p_delta_q2parent = new TProfile2D("p_delta_q2parent", "p_delta_q2parent", 4, 0.5, 4.5, 500, 0, 10);
  TProfile2D *p_v1v1_q2parent = new TProfile2D("p_v1v1_q2parent", "p_v1v1_q2parent", 4, 0.5, 4.5, 500, 0, 10);
  TProfile2D *p_a1a1_q2parent = new TProfile2D("p_a1a1_q2parent", "p_a1a1_q2parent", 4, 0.5, 4.5, 500, 0, 10);

  TH1D *Hist_TPC_EP_east = new TH1D("Hist_TPC_EP_east", "Hist_TPC_EP_east", 100, -3.14, 3.14);
  TH1D *Hist_TPC_EP_west = new TH1D("Hist_TPC_EP_west", "Hist_TPC_EP_west", 100, -3.14, 3.14);
  TH1D *Hist_EPD_EP_east = new TH1D("Hist_EPD_EP_east", "Hist_EPD_EP_east", 100, -3.14, 3.14);
  TH1D *Hist_EPD_EP_west = new TH1D("Hist_EPD_EP_west", "Hist_EPD_EP_west", 100, -3.14, 3.14);
  TProfile *p_phi_Q2_pbp = new TProfile("p_phi_Q2_pbp", "p_phi_Q2_pbp", 500, 0, 10);
  TProfile *p_phi_EPD_west_Q2_pbp = new TProfile("p_phi_EPD_west_Q2_pbp", "p_phi_EPD_west_Q2_pbp", 500, 0, 10);
  TProfile *p_phi_EPD_east_Q2_pbp = new TProfile("p_phi_EPD_east_Q2_pbp", "p_phi_EPD_east_Q2_pbp", 500, 0, 10);
  TProfile *p_phi_TPC_west_Q2_pbp = new TProfile("p_phi_TPC_west_Q2_pbp", "p_phi_TPC_west_Q2_pbp", 500, 0, 10);
  TProfile *p_phi_TPC_east_Q2_pbp = new TProfile("p_phi_TPC_east_Q2_pbp", "p_phi_TPC_east_Q2_pbp", 500, 0, 10);

  TProfile *pTemp_v2 = new TProfile("pTemp_v2","pTemp_v2",13,0.5,13.5,-100,100,"");
	
  char fname_old[200];
  sprintf(fname_old,"cen5.simpleBW_makev2weight_LCC_1e9.root");
  int Weight_Read = ReadWeight(fname_old);cout<<"weight read status: "<<Weight_Read<<endl;
  
  const int nbinsX = get_p_v2_eta_pt_pos_1->GetNbinsX();
  const int nbinsY = get_p_v2_eta_pt_pos_1->GetNbinsY();  
  const double minX = get_p_v2_eta_pt_pos_1->GetXaxis()->GetBinLowEdge(1);
  const double maxX = get_p_v2_eta_pt_pos_1->GetXaxis()->GetBinLowEdge(nbinsX)+get_p_v2_eta_pt_pos_1->GetXaxis()->GetBinWidth(nbinsX);
  const double minY = get_p_v2_eta_pt_pos_1->GetYaxis()->GetBinLowEdge(1);
  const double maxY = get_p_v2_eta_pt_pos_1->GetYaxis()->GetBinLowEdge(nbinsY)+get_p_v2_eta_pt_pos_1->GetYaxis()->GetBinWidth(nbinsY);
  const double v2p1 = get_p_v2_eta_pt_pos_1->GetMean(3);
  const double v2n1 = get_p_v2_eta_pt_neg_1->GetMean(3);
  const double v2p2 = get_p_v2_eta_pt_pos_2->GetMean(3);
  const double v2n2 = get_p_v2_eta_pt_neg_2->GetMean(3);
  const double v2p3 = get_p_v2_eta_pt_pos_3->GetMean(3);
  const double v2n3 = get_p_v2_eta_pt_neg_3->GetMean(3);
  const double v2p4 = get_p_v2_eta_pt_pos_4->GetMean(3);
  const double v2n4 = get_p_v2_eta_pt_neg_4->GetMean(3);
  const double v2p5 = get_p_v2_eta_pt_pos_5->GetMean(3);
  const double v2n5 = get_p_v2_eta_pt_neg_5->GetMean(3); 
  //----------------
  // Loop Evt
  //----------------
  const int NTRKMAX = 5000;
  double TotEvtMQP[3] ={0};
  double TotEvtMQN[3] ={0};

  // Start loop event
  for (int iEvt = 0; iEvt < nEvt; ++iEvt) {
    if (iEvt%1000==0) cout<<"#loop event "<<iEvt<<endl;
    int         centBin = -1;
    double  centrality = 30.5; 
    if(centrality <= 5)                          centBin = 0;
    else if(centrality > 5 &&  centrality <= 10) centBin = 1;    
    else if(centrality > 10 && centrality <= 20) centBin = 2;
    else if(centrality > 20 && centrality <= 30) centBin = 3;
    else if(centrality > 30 && centrality <= 40) centBin = 4;
    else if(centrality > 40 && centrality <= 50) centBin = 5;
    else if(centrality > 50 && centrality <= 60) centBin = 6;
    else if(centrality > 60 && centrality <= 70) centBin = 7;
    
    double Rx = RxVal[centBin]/10.;
//    Rx = (0.8+0.4*gRandom->Rndm())*Rx;
    //Rx = 1;
    double rho0 = rho0Val[centBin];
    double rho2 = rho2Val[centBin];
    double rho3 = rho3Val[centBin];
    double rho4 = rho4Val[centBin];
	
    //rho2 = (-0.4+1.4*gRandom->Rndm())*rho2;
    //rho2 = 0;

    int        nPos=0, nNeg=0, nTrk=0, nPosLowPt=0, nNegLowPt=0, nPosLowPt_xone = 0, nNegLowPt_xone = 0;
    int        nPosLowPt_etacut[20] = {0}, nNegLowPt_etacut[20] = {0};
    int ma_etacut[20] = {0}, mult_diff_etacut[20] = {0};
    double net_Nch_Asym_new = -999, net_Nch_Asym_xone = -999, net_Nch_Asym_full = -999;
    //double sumCos2phiLowPt_etacut{20} = 0 
    double sumCos2phi[6]={0}, sumCosphi[6]={0}, sumSinphi[6]={0}, sumSin2phi[6]={0};
    double sumCos2phiLowPt[6]={0}, sumCosphiLowPt[6]={0}, sumSin2phiLowPt[6]={0}, sumSinphiLowPt[6]={0};
    double pt[NTRKMAX]={0}, phi[NTRKMAX]={0}, x[NTRKMAX]={0}, y[NTRKMAX]={0}, eta[NTRKMAX]={0}, cos2[NTRKMAX]={0};
    int        charge[NTRKMAX]={0}, isTrkLCC[NTRKMAX]={0}, wgt[NTRKMAX];
    int 	isTrkLCC_etacut[NTRKMAX][20] = {0};
    int        particle_type[NTRKMAX]; //11: single, 1: one-in of a pair, 2: both-in of a pair
    double ptmean = 0, etamean = 0, ptmean_p = 0, ptmean_n = 0, etamean_n = 0, etamean_p = 0;
    double pta =0, ptb = 0;
    double v2_bothp_mean =0, v2_bothn_mean=0;
    double v2_both_mean =0, v2_one_mean=0;
    double v2_onep_mean=0, v2_onen_mean=0;
    int ma = 0, mb =0, mc=0;
    double va =0, vb =0;
	
    double sin2out=0, cos2out=0;
    int mout = 0;

    Int_t nSourceNum = (Int_t)fNBD[centBin]->GetRandom();
    if(nSourceNum%2==1)nSourceNum++;
    int flag;
    int flag_etacut[20];
    double cos2_miss, pt_miss, eta_miss;
    // Loop spatial point
    for (int iSpatialPoint=0; iSpatialPoint<nSourceNum; ++iSpatialPoint) {
      double rads = sqrt(gRandom->Rndm());
      double phis = 2*TMath::Pi()*gRandom->Rndm();
      while (RadSys(rads,phis,Rx)>1.) {
        rads = sqrt(gRandom->Rndm());
        phis = 2*TMath::Pi()*gRandom->Rndm();
      }
      double xThisPoint = rads*cos(phis);
      double yThisPoint = rads*sin(phis);
      hXYEmisPoint->Fill(xThisPoint,yThisPoint);
      
      double csthetas = 2.*(gRandom->Rndm()-0.5);
      double thetas = acos(csthetas);
      double etas = -log(tan(thetas/2.));
      double phib = BosPhi(phis,Rx);
      // double rhob = pow(RadSys(rads,phis,Rx),1)*(rho0+rho2*cos(2.*phib)+rho3*cos(3.*phib)+rho4*cos(4.*phib));
      double rhob = pow(RadSys(rads,phis,Rx),1)*(rho0+rho2*cos(2.*phib)); // Here I do not add rhon3 and rhon4 
//	cout<<"rho2: "<<rho2<<endl;
      TLorentzVector bvec;
      bvec.SetPxPyPzE(sinh(rhob)*cos(phib),sinh(rhob)*sin(phib),cosh(rhob)*sinh(etas),cosh(rhob)*cosh(etas));
      TVector3 lp1b;
      lp1b = bvec.BoostVector();

      int nParticleThisPoint = -1;
      double fBkgforLCC = fracLCC[centBin];
//MODIFY THIS BACK!!!!//
	
      do {
        if (gRandom->Rndm() < fBkgforLCC) nParticleThisPoint=2;
        else {nParticleThisPoint=1;}
      }while(nParticleThisPoint<0);

	nParticleThisPoint = 1;
      // loop track at each point
      flag = 0;
      cos2_miss=0;
      pt_miss=0;
      eta_miss=0;
      for(int j=0; j<20; j++)flag_etacut[j]=0;
      for (int iParticle=0; iParticle<nParticleThisPoint; ++iParticle) {

        double E = fBoltz1[centBin]->GetRandom();
        double p1 = sqrt(E*E-fMass*fMass);
        double cstheta = 2.*(gRandom->Rndm()-0.5);
        double theta = acos(cstheta);
        double pt1 = p1*sin(theta);
        double pz1 = p1*cstheta;
        double phi1 = 2.*TMath::Pi()*gRandom->Rndm();
        TLorentzVector lp1;
        lp1.SetPxPyPzE(pt1*cos(phi1),pt1*sin(phi1),pz1,E);
        lp1.Boost(lp1b);

        double ptThisTrk   = lp1.Pt();
        double etaThisTrk = lp1.PseudoRapidity();
        double phiThisTrk = lp1.Phi();
        double wgtThisTrk = PP0[centBin]*exp(-pow(PP1[centBin]/ptThisTrk,PP2[centBin]));
//cout<<wgtThisTrk<<", "<<ptThisTrk<<endl;
        int chargeThisTrk=0;
        if (nParticleThisPoint==2 && iParticle==0) chargeThisTrk=1; 
        else if (nParticleThisPoint==2 && iParticle==1) chargeThisTrk=-1;
        else if (nParticleThisPoint==1) 
	{
	chargeThisTrk = (gRandom->Rndm()>0.5) ? 1 : -1;
	//if(iSpatialPoint<nSourceNum/2)chargeThisTrk = 1;
	}
	else chargeThisTrk = -1;
		//continue;
        if (chargeThisTrk==0) continue;
	//cout<<iSpatialPoint<<", "<<chargeThisTrk<<endl; 
        hPt  ->Fill(ptThisTrk);
        hPt_wgt  ->Fill(ptThisTrk, wgtThisTrk);
        hEta->Fill(etaThisTrk);
        hPhi->Fill(phiThisTrk);
        hV2IntPro->Fill(centrality, cos(2*phiThisTrk));
        Hist_v2_eta->Fill(etaThisTrk, cos(2*phiThisTrk));
        Hist_v2_pt->Fill(ptThisTrk, cos(2*phiThisTrk));


	if(fabs(etaThisTrk)>1){
		mout++;
		sin2out+=sin(2*phiThisTrk);
		cos2out+=cos(2*phiThisTrk);
	}
//	if (ptThisTrk<fPtMin || ptThisTrk>fPtMax) 
        if (ptThisTrk<fPtMin || ptThisTrk>fPtMax || fabs(etaThisTrk)>1) 
        {
          cos2_miss=cos(2*phiThisTrk);
          pt_miss=ptThisTrk;
          eta_miss=etaThisTrk;
          //continue;
        }
        flag++;

//                     cout<<iParticle<<", "<<flag<<", "<<nParticleThisPoint<<endl; 
        if (chargeThisTrk>0) {
          nPos++;
          sumCos2phi[0]+=cos(2*phiThisTrk);
          sumCosphi[0]+=cos(phiThisTrk);
          sumSinphi[0]+=sin(phiThisTrk);
          sumSin2phi[0]+=sin(2*phiThisTrk);
          v2ptPos[0]->Fill(ptThisTrk, cos(2*phiThisTrk));
          hPtspecPos[0]->Fill(ptThisTrk, 1./(ptThisTrk*fPtWd));
        } else {
          nNeg++;
          sumCos2phi[1]+=cos(2*phiThisTrk);
          sumCosphi[1]+=cos(phiThisTrk);
          sumSinphi[1]+=sin(phiThisTrk);
          sumSin2phi[1]+=sin(2*phiThisTrk);
          v2ptNeg[0]->Fill(ptThisTrk, cos(2*phiThisTrk));
          hPtspecNeg[0]->Fill(ptThisTrk, 1./(ptThisTrk*fPtWd));
        }

        if (ptThisTrk>pt_lo && ptThisTrk<pt_up){ // Pt cut for CMW ---> Same with ALICE 5 TeV results (2 GeV)
                            //-->now same with STAR 200 GeV 0.5 GeV
              for(int j=0; j<10; j++){if((etaThisTrk>Eta_lo[j])&&(etaThisTrk<Eta_up[j]))flag_etacut[j]++;}
              if (chargeThisTrk>0) {
                //if(fabs(etaThisTrk)>0.7)
                nPosLowPt++;
                ptmean_p+=ptThisTrk;
                etamean_p+=fabs(etaThisTrk);;
                sumCosphiLowPt[0]+=cos(phiThisTrk);
                sumCos2phiLowPt[0]+=cos(2*phiThisTrk);
                sumSinphiLowPt[0]+=sin(phiThisTrk);
                sumSin2phiLowPt[0]+=sin(2*phiThisTrk); 
		for(int j=0; j<10; j++){if((etaThisTrk>Eta_lo[j])&&(etaThisTrk<Eta_up[j]))nPosLowPt_etacut[j]++;} 
              } else {
                //if(fabs(etaThisTrk)>0.7)
                nNegLowPt++;
                ptmean_n+=ptThisTrk;
                etamean_n+=fabs(etaThisTrk);;
                sumCosphiLowPt[1]+=cos(phiThisTrk);
                sumCos2phiLowPt[1]+=cos(2*phiThisTrk);
                sumSinphiLowPt[1]+=sin(phiThisTrk);
                sumSin2phiLowPt[1]+=sin(2*phiThisTrk);  
		for(int j=0; j<10; j++){if((etaThisTrk>Eta_lo[j])&&(etaThisTrk<Eta_up[j]))nNegLowPt_etacut[j]++;}
              }          
        }
        ptmean +=ptThisTrk;
        etamean += fabs(etaThisTrk);
        pt_eta->Fill(etaThisTrk, ptThisTrk);
        pt[nTrk]   = ptThisTrk; 
        phi[nTrk] = phiThisTrk;
        eta[nTrk] = etaThisTrk;
        charge[nTrk] = chargeThisTrk;
        cos2[nTrk] = cos(2*phiThisTrk);
        x[nTrk] = xThisPoint;
        y[nTrk] = yThisPoint;
        wgt[nTrk] = wgtThisTrk;
        pChargeXYEmisPoint[0]->Fill(xThisPoint,yThisPoint,chargeThisTrk);
        if (nParticleThisPoint==2) isTrkLCC[nTrk] = 1;
      	for(int j=0; j<20; j++){
        	if(flag_etacut[j]==2)isTrkLCC_etacut[nTrk][j]= 1;
	}
        nTrk++;
      } // Track
      if(nParticleThisPoint==2)Hist_dpt_deta->Fill(eta[nTrk-1]-eta[nTrk-2], pt[nTrk-1]-pt[nTrk-2]);
      if(nParticleThisPoint==2&&flag==2){
        particle_type[nTrk-2] = 2;
        particle_type[nTrk-1] = 2;
        ma++;
	nPosLowPt_xone++; nNegLowPt_xone++;
        v2_both_mean += cos2[nTrk-2]*100.;
        v2_both_mean += cos2[nTrk-1]*100.;
	pta +=pt[nTrk-2];
	pta +=pt[nTrk-1];
	if(charge[nTrk-1]<0&&charge[nTrk-2]>0){v2_bothp_mean+=cos2[nTrk-2]*100.;v2_bothn_mean+=cos2[nTrk-1]*100.;}
        else if(charge[nTrk-1]>0&&charge[nTrk-2]<0){v2_bothp_mean+=cos2[nTrk-1]*100.;v2_bothn_mean+=cos2[nTrk-2]*100.;}
        p_v2_pt_both->Fill(pt[nTrk-2], cos2[nTrk-2]*100.);
        p_v2_pt_both->Fill(pt[nTrk-1], cos2[nTrk-1]*100.);
        h_pt_both->Fill(pt[nTrk-1]);
	      h_pt_both->Fill(pt[nTrk-2]);
        p_v2_eta_both->Fill(eta[nTrk-2], cos2[nTrk-2]*100.);
        p_v2_eta_both->Fill(eta[nTrk-1], cos2[nTrk-1]*100.);
        hist_eta_pt_both->Fill(eta[nTrk-1],pt[nTrk-1]);
        hist_eta_pt_both->Fill(eta[nTrk-2],pt[nTrk-2]);
        p_v2_eta_pt_both->Fill(eta[nTrk-1],pt[nTrk-1],cos2[nTrk-1]*100.);
        p_v2_eta_pt_both->Fill(eta[nTrk-2],pt[nTrk-2],cos2[nTrk-2]*100.);
      }
      if(nParticleThisPoint==2&&flag==1){
  	//cout<<"one in case!!!"<<endl;
        particle_type[nTrk-1] = 1;
        if(charge[nTrk-1]<0){mb++;v2_onen_mean +=cos2[nTrk-1]*100.;}
	else if (charge[nTrk-1]>0){mc++;v2_onep_mean +=cos2[nTrk-1]*100.;}
	ptb +=pt[nTrk-1];
        v2_one_mean += cos2[nTrk-1]*100.;
	h_pt_one->Fill(pt[nTrk-1]);
        hist_eta_pt_one->Fill(eta[nTrk-1],pt[nTrk-1]);
        p_v2_eta_pt_one->Fill(eta[nTrk-1],pt[nTrk-1],cos2[nTrk-1]*100.);
        p_v2_pt_one->Fill(pt[nTrk-1], cos2[nTrk-1]*100.);
        p_v2_eta_one->Fill(eta[nTrk-1], cos2[nTrk-1]*100.);
        p_v2_eta_miss->Fill(eta_miss, cos2_miss*100.);
        p_v2_pt_miss->Fill(pt_miss, cos2_miss*100.);
      }
      else if(nParticleThisPoint==1&&flag==1){
		//cout<<"single particle"<<endl;
	if(charge[nTrk-1]>0)nPosLowPt_xone++;
	else if(charge[nTrk-1]<0)nNegLowPt_xone++;
      }
    } // Spatial point
    ptmean/= (float)nTrk;
    etamean/=(float)nTrk;
    ptmean_n/=(float)nNegLowPt;
    ptmean_p/=(float)nPosLowPt;
    etamean_n/=(float)nNegLowPt;
    etamean_p/=(float)nPosLowPt;
    v2_one_mean/=(float)(mb+mc);
    v2_both_mean/=(float)ma*2.;
    v2_bothp_mean/=(float)ma;
    v2_bothn_mean/=(float)ma;
    v2_onen_mean/=(float)mb;
    v2_onep_mean/=(float)mc;
    pta/=(float)ma*2.;
    ptb/=(float)(mb+mc);
    Double_t v2posmean = sumCos2phiLowPt[0]/nPosLowPt*100.;
    Double_t v2negmean = sumCos2phiLowPt[1]/nNegLowPt*100.;
    Double_t v2mean = (sumCos2phiLowPt[0]+sumCos2phiLowPt[1])*100./(nPosLowPt+nNegLowPt);
     //if(mout==0)continue;
    Double_t sumCos2 = sumCos2phiLowPt[0]+sumCos2phiLowPt[1];
    Double_t sumSin2 = sumSin2phiLowPt[0]+sumSin2phiLowPt[1];
    //Double_t q2out=0;
    Double_t q2out = ((sin2out*sin2out)+(cos2out*cos2out))/(float)mout/(1+(float)mout*v2_miss_average*v2_miss_average);
    Double_t q2in = (sumCos2*sumCos2+sumSin2*sumSin2)/(float)(nPosLowPt+nNegLowPt)/(1+(float)(nPosLowPt+nNegLowPt)*v2_miss_average*v2_miss_average);
    if(TMath::IsNaN(v2posmean)||!TMath::Finite(v2posmean)){
	cout<<"check mean v2 pos: "<<sumCos2phiLowPt[0]<<", "<<nPosLowPt<<endl;
	continue;
    }
    if(TMath::IsNaN(v2negmean)||!TMath::Finite(v2negmean)){
        cout<<"check mean v2 neg: "<<sumCos2phiLowPt[1]<<", "<<nNegLowPt<<endl;
        continue;
    }
    //if(nTrk<mult_lo || nTrk>mult_up)continue;
    double totNum = nSourceNum*fracLCC[centBin]*2+nSourceNum*(1-fracLCC[centBin]);

//     cout<<totNum<<"   "<<nTrk<<"  ratio : "<<nTrk/totNum<<endl;

    fMultCheck->Fill(nTrk, totNum);
    fLccCheck->Fill(nTrk/totNum);
    fMultEvt[0]->Fill(nPosLowPt+nNegLowPt);
    v2_mult->Fill(nTrk, (v2posmean+v2negmean)/2.);
    p_v2_rho2_Rx->Fill(rho2, Rx, (v2posmean+v2negmean)/2.);   
    if(nNegLowPt==0||nPosLowPt==0)continue; 
    double net_Nch_Asym = -999.;
    net_Nch_Asym = (double)(nPosLowPt-nNegLowPt)/(nPosLowPt+nNegLowPt);
    net_Nch_Asym_full = (double)(nPos-nNeg)/(nPos+nNeg);

    for(int j=0; j<20; j++){
	//cout<<"counts"<<nPosLowPt_etacut[j]<<", "<<nNegLowPt_etacut[j]<<endl;
      if(nPosLowPt_etacut[j]+nPosLowPt_etacut[j]>0)ach_etacut[j] = (double)(nPosLowPt_etacut[j]-nNegLowPt_etacut[j])/(nPosLowPt_etacut[j]+nNegLowPt_etacut[j]);
      else ach_etacut[j] = -999;
	//cout<<nPosLowPt_etacut[j]<<", "<<nNegLowPt_etacut[j]<<","<<ach_etacut[j]<<endl;
      if(fabs(ach_etacut[j]) < 1.01) hist_ach[j]->Fill(ach_etacut[j]);
    }

    Hist_ach_full->Fill(net_Nch_Asym_full, net_Nch_Asym);
    hAch->Fill(net_Nch_Asym);
    rhs->Fill(net_Nch_Asym, (float)ma*((float)nPosLowPt+(float)nNegLowPt)/((float)nPosLowPt*(float)nNegLowPt)*(v2_both_mean-v2_one_mean));
    rhs1->Fill(net_Nch_Asym, (float)ma*((float)nPosLowPt-(float)nNegLowPt)/((float)nPosLowPt*(float)nNegLowPt)*(v2_both_mean-v2_one_mean));
    meanv2_v2a->Fill(v2mean, v2_both_mean);
    meanv2_v2b->Fill(v2mean, v2_one_mean);
    v2a_v2b->Fill(v2_one_mean, v2_both_mean);
    v2b_v2a->Fill(v2_both_mean, v2_one_mean);
    hist_v2a_v2b->Fill(v2_one_mean, v2_both_mean);
    dptab_dv2ab->Fill(v2_both_mean-v2_one_mean, pta-ptb);
    Hist_dptab_dv2ab->Fill(v2_both_mean-v2_one_mean, pta-ptb);
    v2a_q2out->Fill(q2out, v2_both_mean);
    v2b_q2out->Fill(q2out, v2_one_mean);
    meanv2_q2out->Fill(q2out, v2mean);
    meanv2mvb_q2out->Fill(q2out, v2mean-v2_one_mean);
    v2a_q2in->Fill(q2in, v2_both_mean);
    v2b_q2in->Fill(q2in, v2_one_mean);
    meanv2_q2in->Fill(q2in, v2mean);
    meanv2mvb_q2in->Fill(q2in, v2mean-v2_one_mean);
  //  rhs1->Fill(net_Nch_Asym, (v2_bothn_mean*(float)ma+v2_onen_mean*(float)mb)/((float)ma+(float)mb)-(v2_bothp_mean*(float)ma+v2_onep_mean*(float)mc)/((float)ma+(float)mc));
//rhs1->Fill(net_Nch_Asym, (float)ma*((float)mc-(float)mb)*(v2_both_mean-v2_one_mean)/((float)ma+(float)mb)/((float)ma+(float)mc));
//rhs1->Fill(net_Nch_Asym, (float)ma*((float)nPosLowPt-(float)nNegLowPt)*(v2_both_mean-v2_one_mean)/((float)ma+(float)mb)/((float)ma+(float)mc));
//cout<<v2negmean<<", "<<v2posmean<<", "<<(v2_bothn_mean*(float)ma+v2_onen_mean*mb)/((float)ma+(float)mb)<<", "<<(v2_bothp_mean*(float)ma+v2_onep_mean*mc)/((float)ma+(float)mc)<<endl;
//cout<<v2negmean<<", "<<v2posmean<<", "<<(v2_bothn_mean*(float)ma+v2_onen_mean*mb)/((float)ma+(float)mb)<<", "<<(v2_bothp_mean*(float)ma+v2_onep_mean*mc)/((float)ma+(float)mc)<<endl;
    //cout<<ma<<", "<<mb<<", "<<mc<<", "<<nPosLowPt<<", "<<nNegLowPt<<endl;
//    cout<<v2_both_mean<<", "<<v2_one_mean<<endl;
//	cout<<net_Nch_Asym<<", "<<(float)ma*((float)nPosLowPt+(float)nNegLowPt)/((float)nPosLowPt*(float)nNegLowPt)*(v2_both_mean-v2_one_mean)<<", "<<ma<<", "<<nPosLowPt<<", "<<nNegLowPt<<", "<<v2_both_mean<<", "<<v2_one_mean<<endl;
    pv2posAchLowPt->Fill(net_Nch_Asym,v2posmean);
    pv2negAchLowPt->Fill(net_Nch_Asym,v2negmean);
//	pv2negAchLowPt->Fill(net_Nch_Asym,(v2_bothn_mean*(float)ma+v2_onen_mean*(float)mb)/((float)ma+(float)mb));
//	pv2posAchLowPt->Fill(net_Nch_Asym,(v2_bothp_mean*(float)ma+v2_onep_mean*(float)mc)/((float)ma+(float)mc));
    pv2posAch->Fill(net_Nch_Asym,sumCos2phi[0]/nPos*100.);
    pv2negAch->Fill(net_Nch_Asym,sumCos2phi[1]/nNeg*100.);
    pv2posAchLowPtNWgt->Fill(net_Nch_Asym,v2posmean,nPosLowPt);
    pv2negAchLowPtNWgt->Fill(net_Nch_Asym,v2negmean,nNegLowPt);
    pv2posAchNWgt->Fill(net_Nch_Asym,sumCos2phi[0]/nPos*100.,nPos);
    pv2negAchNWgt->Fill(net_Nch_Asym,sumCos2phi[1]/nNeg*100.,nNeg);

v2_onep_Ach->Fill(net_Nch_Asym, v2_onep_mean);
v2_onen_Ach->Fill(net_Nch_Asym, v2_onen_mean);
v2_both_Ach->Fill(net_Nch_Asym, v2_both_mean);
v2_one_Ach->Fill(net_Nch_Asym, v2_one_mean); 
mult_both_Ach->Fill(net_Nch_Asym, nPosLowPt+nNegLowPt);
mult_a_Ach->Fill(net_Nch_Asym, ma); 
mult_maboth_Ach->Fill(net_Nch_Asym, (float)ma/(float)(nPosLowPt+nNegLowPt));
dv2_both_Ach->Fill(net_Nch_Asym, v2_bothn_mean-v2_bothp_mean);

    mult_ach->Fill(net_Nch_Asym, nTrk);
    ptmean_ach->Fill(net_Nch_Asym, ptmean);
    ptmeann_ach->Fill(net_Nch_Asym, ptmean_n);
    ptmeanp_ach->Fill(net_Nch_Asym, ptmean_p);
    etamean_ach->Fill(net_Nch_Asym, etamean);
    etameann_ach->Fill(net_Nch_Asym, etamean_n);
    etameanp_ach->Fill(net_Nch_Asym, etamean_p);

/*
    if (net_Nch_Asym >-99) {
      if(net_Nch_Asym < (MeanNetChargeAsym - (RMSNetChargeAsym)))continue;
      else if(net_Nch_Asym < (MeanNetChargeAsym - (0.5*RMSNetChargeAsym))) Hist_netChAsym_bin->Fill(1,net_Nch_Asym);
      else if(net_Nch_Asym < (MeanNetChargeAsym - (0.3*RMSNetChargeAsym))) Hist_netChAsym_bin->Fill(2,net_Nch_Asym);
      else if(net_Nch_Asym < (MeanNetChargeAsym + (0.3*RMSNetChargeAsym))) Hist_netChAsym_bin->Fill(3,net_Nch_Asym);
      else if(net_Nch_Asym < (MeanNetChargeAsym + (0.5*RMSNetChargeAsym))) Hist_netChAsym_bin->Fill(4,net_Nch_Asym);
      else if (net_Nch_Asym < (MeanNetChargeAsym + (RMSNetChargeAsym)))Hist_netChAsym_bin->Fill(5,net_Nch_Asym);
      else continue;
    }
*/
          if (net_Nch_Asym >-99) {
                if(net_Nch_Asym < (MeanNetChargeAsym - RMSNetChargeAsym)) Hist_netChAsym_bin->Fill(1,net_Nch_Asym);
                else if(net_Nch_Asym < (MeanNetChargeAsym - (0.3*RMSNetChargeAsym))) Hist_netChAsym_bin->Fill(2,net_Nch_Asym);
                else if(net_Nch_Asym < (MeanNetChargeAsym + (0.3*RMSNetChargeAsym))) Hist_netChAsym_bin->Fill(3,net_Nch_Asym);
                else if(net_Nch_Asym < (MeanNetChargeAsym + RMSNetChargeAsym)) Hist_netChAsym_bin->Fill(4,net_Nch_Asym);
                else Hist_netChAsym_bin->Fill(5,net_Nch_Asym);

          }

  //CMW added here//

  int nSwitchTotalCMW = (int)fabs((nPos-nNeg)*fCMWVal[centBin]);
//  int mult_diff_etacut = 
    for(int j=0; j<20; j++){
        //nSwitchTotalCMW[j] = (int)fabs((nPosLowPt_etacut[j]-nNegLowPt_etacut[j]))*5;
	mult_etacut->Fill(j, nPosLowPt_etacut[j]+nNegLowPt_etacut[j]); 
	//cout<<"before CMW: "<<j<<", "<<nPosLowPt_etacut[j]<<", "<<nNegLowPt_etacut[j]<<endl;
	//numCMW_etacut->Fill(j, nSwitchTotalCMW[j]); 
	//fracCMW_etacut->Fill(j, (float)nSwitchTotalCMW[j]/(nPosLowPt_etacut[j]+nNegLowPt_etacut[j]));
        //cout<<"checkCMW"<<j<<", "<<nPosLowPt_etacut[j]-nNegLowPt_etacut[j]<<", "<<  nSwitchTotalCMW[j]<<endl;
	//mult_diff_etacut[j] = nPosLowPt_etacut[j]-nNegLowPt_etacut[j];
	nPosLowPt_etacut[j] =0;
	nNegLowPt_etacut[j] =0;
	//cout<<mult_diff_etacut[j]<<endl;
    }
//cout<<"before CMW: "<<nPosLowPt<<", "<<nNegLowPt<<endl;	
    // if (nSwitchTotalCMW>0) cout<<nPos<<" "<<nNeg<<" "<<nSwitchTotalCMW<<endl;
//    pAch_nSwitchCMW->Fill(net_Nch_Asym,nSwitchTotalCMW);

    nPos=0; nNeg=0;
    nPosLowPt=0; nNegLowPt=0;
    int nSwitchCMW = 0;
    int IsSwitchedCMW[NTRKMAX]={0};
    for (int iTrk = 0; iTrk < NTRKMAX; ++iTrk) {
      // break;
      if (charge[iTrk]==0) break;
	
      // loop for switching charge
      for (int jTrk = iTrk+1; jTrk < NTRKMAX; ++jTrk) {
        // no switch if switching time already reaches the maximum
        if (nSwitchCMW>=nSwitchTotalCMW) break;
        if (charge[jTrk]==0) break;
        // no switch if iTrk or jTrk is from LCC
        if (isTrkLCC[iTrk]==1) break;
        if (isTrkLCC[jTrk]==1) continue;
        // no switch if iTrk or jTrk is already switched
//        if (IsSwitchedCME[iTrk]==1) break;
        if (IsSwitchedCMW[iTrk]==1) break;
//        if (IsSwitchedCME[jTrk]==1) continue;
        if (IsSwitchedCMW[jTrk]==1) continue;
	//if (fabs(eta[iTrk])>Eta_cuts[j] || fabs(eta[jTrk])>Eta_cuts[j])continue;
        if (net_Nch_Asym>0) {
          if ((y[iTrk]>0 && charge[iTrk]>0 && y[jTrk]>0 && charge[jTrk]<0 && y[jTrk]>y[iTrk]) ||
              (y[iTrk]>0 && charge[iTrk]<0 && y[jTrk]>0 && charge[jTrk]>0 && y[jTrk]<y[iTrk]) ||
              (y[iTrk]<0 && charge[iTrk]>0 && y[jTrk]<0 && charge[jTrk]<0 && y[jTrk]<y[iTrk]) ||
              (y[iTrk]<0 && charge[iTrk]<0 && y[jTrk]<0 && charge[jTrk]>0 && y[jTrk]>y[iTrk])
             ) {
	    //cout<<"check!!!"<<endl;
            charge[iTrk] = -charge[iTrk];
            charge[jTrk] = -charge[jTrk];
            IsSwitchedCMW[iTrk]=1; IsSwitchedCMW[jTrk]=1;
            nSwitchCMW++;
            break;
          }
        } else {
          if ((y[iTrk]>0 && charge[iTrk]<0 && y[jTrk]>0 && charge[jTrk]>0 && y[jTrk]>y[iTrk]) ||
              (y[iTrk]>0 && charge[iTrk]>0 && y[jTrk]>0 && charge[jTrk]<0 && y[jTrk]<y[iTrk]) ||
              (y[iTrk]<0 && charge[iTrk]<0 && y[jTrk]<0 && charge[jTrk]>0 && y[jTrk]<y[iTrk]) ||
              (y[iTrk]<0 && charge[iTrk]>0 && y[jTrk]<0 && charge[jTrk]<0 && y[jTrk]>y[iTrk])
             ) {
            charge[iTrk] = -charge[iTrk];
            charge[jTrk] = -charge[jTrk];
            IsSwitchedCMW[iTrk]=1; IsSwitchedCMW[jTrk]=1;
            nSwitchCMW++;
            break;
          }
        } // ach
      } // jTrk

      if (net_Nch_Asym>0) {
        pChargeXYEmisPoint[3]->Fill(x[iTrk],y[iTrk],charge[iTrk]); // CMW 1 only
        pChargeXYEmisPoint[5]->Fill(x[iTrk],y[iTrk],charge[iTrk]); // CME 1 + CMW 1
        pChargeXYEmisPoint[7]->Fill(x[iTrk],y[iTrk],charge[iTrk]); // CME 2 + CMW 1
      } else {
        pChargeXYEmisPoint[4]->Fill(x[iTrk],y[iTrk],charge[iTrk]); // CMW 2 only
        pChargeXYEmisPoint[6]->Fill(x[iTrk],y[iTrk],charge[iTrk]); // CME 1 + CMW 2
        pChargeXYEmisPoint[8]->Fill(x[iTrk],y[iTrk],charge[iTrk]); // CME 2 + CMW 2
      }

      if (charge[iTrk]>0) {
        nPos++;
        sumCos2phi[4]+=cos(2*phi[iTrk]);
        sumCosphi[4]+=cos(phi[iTrk]);
        sumSinphi[4]+=sin(phi[iTrk]);
        v2ptPos[2]->Fill(pt[iTrk], cos(2*phi[iTrk]));
        hPtspecPos[2]->Fill(pt[iTrk], 1./(pt[iTrk]*fPtWd));
      } else {
        nNeg++;
        sumCos2phi[5]+=cos(2*phi[iTrk]);
        sumCosphi[5]+=cos(phi[iTrk]);
        sumSinphi[5]+=sin(phi[iTrk]);
        v2ptNeg[2]->Fill(pt[iTrk], cos(2*phi[iTrk]));
        hPtspecNeg[2]->Fill(pt[iTrk], 1./(pt[iTrk]*fPtWd));
      }

      if (pt[iTrk]>pt_lo && pt[iTrk]<pt_up){
            if (charge[iTrk]>0) {
                nPosLowPt++;
                sumCos2phiLowPt[4]+=cos(2*phi[iTrk]);
            } else {
                nNegLowPt++;
                sumCos2phiLowPt[5]+=cos(2*phi[iTrk]);
            }          
      }

    } // iTrk

//cout<<"after CMW: "<<nPosLowPt<<", "<<nNegLowPt<<endl;
    fMultEvt[2]->Fill(nPosLowPt+nNegLowPt);

    if (calcTypCMW){
        //===================Fill CMW Profile Histograms===================
        pv2posAch_AftCMW->Fill(net_Nch_Asym,sumCos2phiLowPt[4]/nPosLowPt);
        pv2negAch_AftCMW->Fill(net_Nch_Asym,sumCos2phiLowPt[5]/nNegLowPt);
        //=================== CMW filling done ==========================

    }

/*
    for(int j=0; j<20; j++){
        //cout<<"counts"<<nPosLowPt_etacut[j]<<", "<<nNegLowPt_etacut[j]<<endl;
      if(nPosLowPt_etacut[j]+nPosLowPt_etacut[j]>0)ach_etacut[j] = (double)(nPosLowPt_etacut[j]-nNegLowPt_etacut[j])/(nPosLowPt_etacut[j]+nNegLowPt_etacut[j]);
      else ach_etacut[j] = -999;
      //hist_ach[j]->Fill(ach_etacut[j]);
    }
*/
    if(order==1)continue;


    //-------------------
    // ESS analysis here
    //-------------------

    //Q2 & Q2_parent
    double mQQx=0., mQQy=0., mQQxb=0., mQQyb=0., mQQx_parent = 0.,mQQy_parent = 0.;
		long int Qcount = 0, Qcountb = 0;
		long int Qcount_parent = 0;
		double Q2=0; double Q2_parent=0; double Q2b=0;


    for (int iTrk = 0; iTrk < nTrk; iTrk++){
      if(pt[iTrk]<pt_lo || pt[iTrk]>pt_up) continue;
			if(fabs(eta[iTrk])<1){
				mQQx += cos(phi[iTrk]*nHar);
				mQQy += sin(phi[iTrk]*nHar);
      				Qcount++;
			}
			else if(fabs(eta[iTrk])<3.){
                                mQQxb += cos(phi[iTrk]*nHar);
                                mQQyb += sin(phi[iTrk]*nHar);
                                Qcountb++;
                        }

      for (int jTrk = iTrk+1; jTrk < nTrk; jTrk++){
        if(pt[jTrk]<pt_lo || pt[jTrk]>pt_up) continue;
	if(fabs(eta[jTrk])>1)continue;
				TLorentzVector lA; lA.SetPxPyPzE(pt[iTrk] *cos(phi[iTrk]),pt[iTrk] *sin(phi[iTrk]),pt[iTrk] *sinh(eta[iTrk]), sqrt(fMass*fMass+pt[iTrk]*pt[iTrk]*cosh(eta[iTrk])*cosh(eta[iTrk])));
				TLorentzVector lB; lB.SetPxPyPzE(pt[jTrk] *cos(phi[jTrk]),pt[jTrk] *sin(phi[jTrk]),pt[jTrk] *sinh(eta[jTrk]), sqrt(fMass*fMass+pt[jTrk]*pt[jTrk]*cosh(eta[jTrk])*cosh(eta[jTrk])));
				double phi_parent = (lA+lB).Phi();
				mQQx_parent += cos(phi_parent*nHar);
				mQQy_parent += sin(phi_parent*nHar);
				Qcount_parent++;
      }
    }

		Q2 = double(mQQx*mQQx+mQQy*mQQy)/100./(double(Qcount)/100. + pow(double(Qcount*v2_averaged[centBin]/10.),2));
		Q2b = double(mQQxb*mQQxb+mQQyb*mQQyb)/100./(double(Qcountb)/100. + pow(double(Qcountb*v2_averaged[centBin]/10.),2));
		Q2_parent = double(mQQx_parent*mQQx_parent+mQQy_parent*mQQy_parent)/100./(double(Qcount_parent)/100. + pow(double(Qcount_parent*v2_parent_averaged[centBin]/10.),2));
		p_RefMult_Q2->Fill(Q2,Qcount);
		Hist_RefMult_Q2->Fill(Q2,Qcount);
		p_RefMult_parentQ2->Fill(Q2_parent,Qcount);
		Hist_RefMult_Q2_parent->Fill(Q2_parent,Qcount);
		Hist_Q->Fill(sqrt(Q2));
		Hist_Q2->Fill(Q2);
		Hist_Q2b->Fill(Q2b);
		Hist_Q2_parent->Fill(Q2_parent);
    Hist_netChAsym_Q2->Fill(Q2, net_Nch_Asym);
    p_netChAsym_Q2->Fill(Q2, net_Nch_Asym);
    meanv2_q2parent->Fill(Q2_parent, v2mean);
    //real analysis
    double v2=0, v2_parent=0;
    double v2_parentsum =0;
    double meanpt_parent = 0;
    double gamma =0, delta =0;
    double gammab =0, deltab=0;
    int mparent=0;

    //calculate EP

    TVector2 mQ1, mQ2, mQ1A, mQ2A;//> 1.5 range used for EP
    Double_t mQx1=0., mQy1=0., mQx2=0., mQy2=0., mQx1A=0., mQy1A=0., mQx2A=0., mQy2A=0.;//EP
    int Ecount = 0, Wcount =0, EcountA = 0, WcountA =0;
    float mQQx1=0., mQQy1=0.,mQQx11=0., mQQy11=0.,mQQx12=0., mQQy12=0.,mQQx13=0., mQQy13=0.;//4 Q regions
    Qcount = 0;
    int Qcount1 = 0, Qcount2 = 0, Qcount3 = 0;

    //loop through matched primary tracks (the POI)
    // First loop for Q and EP
    for(int iTrk = 0; iTrk < nTrk; iTrk++){
      double Pt = pt[iTrk];
      double Charge = charge[iTrk];
      double Eta = eta[iTrk];
      double Phi = phi[iTrk];
      if(Pt > pt_up || Pt < pt_lo) continue;

      //calculate 4 Q                 
      if( fabs(Eta)<Eta_ESE_Cut)  {
              mQQx1 += cos(Phi*2.);
              mQQy1 += sin(Phi*2.);
              Qcount++;
      }
      else{
              mQQx13 += cos(Phi*2.);
              mQQy13 += sin(Phi*2.);
              Qcount3++;
      }

      if(fabs(Eta)<Eta_ESE_Cut) {
              if(iTrk< int(nTrk/3.)){
                      mQQx11 += cos(Phi*2.);
                      mQQy11 += sin(Phi*2.);
                      Qcount1++;
              }
              else{
                      mQQx12 += cos(Phi*2.);
                      mQQy12 += sin(Phi*2.);
                      Qcount2++;
              }
      }

      if(Eta > 1.2)
      {
              mQx1 +=Pt*cos(Phi*2.);
              mQy1 +=Pt*sin(Phi*2.);
              Ecount++;
      }
      else if(Eta < -1.2)
      {
              mQx2 += Pt* cos(Phi* 2.);
              mQy2 += Pt* sin(Phi* 2.);
              Wcount++;
      }
      if(Eta > 0.3 && Eta < Eta_ESE_Cut)
      {
              mQx1A +=Pt*cos(Phi*2.);
              mQy1A +=Pt*sin(Phi*2.);
              EcountA++;
      }
      else if(Eta < 0.3 && Eta > -Eta_ESE_Cut)
      {
              mQx2A += Pt* cos(Phi* 2.);
              mQy2A += Pt* sin(Phi* 2.);
              WcountA++;
      }

    }  //Track

//   cout<<mQx1<<", "<<mQy1<<", "<<mQx2<<", "<<mQy2<<endl;
    if((mQx1==0 || mQy1==0 || mQx2==0 || mQy2==0) ) continue;
    hMult->Fill(Qcount);

    float Q21 = double(mQQx1*mQQx1+mQQy1*mQQy1)/100./(double(Qcount)/100. + pow(double(Qcount*v2_averaged[centBin]/10.),2));
    float Qa2 = double(mQQx11*mQQx11+mQQy11*mQQy11)/100./(double(Qcount1)/100. + pow(double(Qcount1*v2_averaged[centBin]/10.),2));
    float Qb2 = double(mQQx12*mQQx12+mQQy12*mQQy12)/100./(double(Qcount2)/100. + pow(double(Qcount2*v2_averaged[centBin]/10.),2));
    float Qc2 = double(mQQx13*mQQx13+mQQy13*mQQy13)/100./(double(Qcount3)/100. + pow(double(Qcount3*v2_averaged[centBin]/10.),2));

    mQ1.Set(mQx1, mQy1); mQ2.Set(mQx2, mQy2);
    mQ1A.Set(mQx1A, mQy1A);mQ2A.Set(mQx2A, mQy2A);
    float TPC_EP_east_new = mQ1A.Phi()/2.;  //Sub event plane psi_n
    float TPC_EP_west_new = mQ2A.Phi()/2.;
    float EPD_EP_east_new = mQ1.Phi()/2.;  //Sub event plane psi_n
    float EPD_EP_west_new = mQ2.Phi()/2.;
    float cos_fb = cos(2.*TPC_EP_east_new-2.*TPC_EP_west_new);
    float cos_fb_EPD = cos(2.*EPD_EP_east_new-2.*EPD_EP_west_new);
    Hist_TPC_EP_east->Fill(TPC_EP_east_new);
    Hist_TPC_EP_west->Fill(TPC_EP_west_new);
    Hist_EPD_EP_east->Fill(EPD_EP_east_new);
    Hist_EPD_EP_west->Fill(EPD_EP_west_new);
    Hist_cos->Fill(1, cos_fb); //resolution value for this event. will do for all events then sqrt
    Hist_cos->Fill(2, cos_fb_EPD);
    p_cos_Q2->Fill(Q2,cos_fb);
    p_cos_EPD_Q2->Fill(Q2,cos_fb_EPD);
    p_cos_Q2_parent->Fill(Q2_parent, cos_fb);
    p_cos_EPD_Q2_parent->Fill(Q2_parent, cos_fb_EPD);

    if(net_Nch_Asym>-99) {
          p_netChAsym_cos->Fill(net_Nch_Asym,cos_fb);
          if(net_Nch_Asym < (MeanNetChargeAsym - RMSNetChargeAsym)) {
                  Hist_cos_Ach->Fill(1,cos_fb);
                  //Hist_cos_Ach->Fill(1+5,cos_fb_pos, Eweight);
                  //Hist_cos_Ach->Fill(1+10,cos_fb_neg, Eweight);
                  Hist_cos_Ach->Fill(1+20,cos_fb_EPD);
                  p_cos_Q2_Ach1->Fill(Q2, cos_fb);
                  p_cos_Q2_parent_Ach1->Fill(Q2_parent, cos_fb);
                  p_cos_EPD_Q2_Ach1->Fill(Q2, cos_fb_EPD);
                  p_cos_EPD_Q2_parent_Ach1->Fill(Q2_parent, cos_fb_EPD);
          }
          else if(net_Nch_Asym < (MeanNetChargeAsym - (0.3*RMSNetChargeAsym))) {
                  Hist_cos_Ach->Fill(2,cos_fb);
                  //Hist_cos_Ach->Fill(2+5,cos_fb_pos, Eweight);
                  //Hist_cos_Ach->Fill(2+10,cos_fb_neg, Eweight);
                  Hist_cos_Ach->Fill(2+15,cos_fb_EPD);
                  p_cos_Q2_Ach2->Fill(Q2, cos_fb);
                  p_cos_Q2_parent_Ach2->Fill(Q2_parent, cos_fb);
                  p_cos_EPD_Q2_Ach2->Fill(Q2, cos_fb_EPD);
                  p_cos_EPD_Q2_parent_Ach2->Fill(Q2_parent, cos_fb_EPD);
          }
          else if(net_Nch_Asym < (MeanNetChargeAsym + (0.3*RMSNetChargeAsym))) {
                  Hist_cos_Ach->Fill(3,cos_fb);
                  //Hist_cos_Ach->Fill(3+5,cos_fb_pos, Eweight);
                  //Hist_cos_Ach->Fill(3+10,cos_fb_neg, Eweight);
                  Hist_cos_Ach->Fill(3+20,cos_fb_EPD);
                  p_cos_Q2_Ach3->Fill(Q2, cos_fb);
                  p_cos_Q2_parent_Ach3->Fill(Q2_parent, cos_fb);
                  p_cos_EPD_Q2_Ach3->Fill(Q2, cos_fb_EPD);
                  p_cos_EPD_Q2_parent_Ach3->Fill(Q2_parent, cos_fb_EPD);
          }
          else if(net_Nch_Asym < (MeanNetChargeAsym + RMSNetChargeAsym)) {
                  Hist_cos_Ach->Fill(4,cos_fb);
                  //Hist_cos_Ach->Fill(4+5,cos_fb_pos, Eweight);
                  //Hist_cos_Ach->Fill(4+10,cos_fb_neg, Eweight);
                  Hist_cos_Ach->Fill(4+20,cos_fb_EPD);
                  p_cos_Q2_Ach4->Fill(Q2, cos_fb);
                  p_cos_Q2_parent_Ach4->Fill(Q2_parent, cos_fb);
                  p_cos_EPD_Q2_Ach4->Fill(Q2, cos_fb_EPD);
                  p_cos_EPD_Q2_parent_Ach4->Fill(Q2_parent, cos_fb_EPD);
          }
          else {
                  Hist_cos_Ach->Fill(5,cos_fb);
                  //Hist_cos_Ach->Fill(5+5,cos_fb_pos, Eweight);
                  //Hist_cos_Ach->Fill(5+10,cos_fb_neg, Eweight);
                  Hist_cos_Ach->Fill(5+20,cos_fb_EPD);
                  p_cos_Q2_Ach5->Fill(Q2, cos_fb);
                  p_cos_Q2_parent_Ach5->Fill(Q2_parent, cos_fb);
                  p_cos_EPD_Q2_Ach5->Fill(Q2, cos_fb_EPD);
                  p_cos_EPD_Q2_parent_Ach5->Fill(Q2_parent, cos_fb_EPD);
          }
	}
	
  
    for (int iTrk = 0; iTrk < nTrk; iTrk++){
      if(pt[iTrk]<pt_lo || pt[iTrk]>pt_up) continue;
      if(fabs(eta[iTrk])>Eta_ESE_Cut)continue;

      double Pt = pt[iTrk];
      double v2 = cos(nHar*phi[iTrk]) * 100;
      double v2b1 = cos(2.*phi[iTrk] - 2.*TPC_EP_east_new)*100;
      double v2b2 = cos(2.*phi[iTrk] - 2.*TPC_EP_west_new)*100;
      double v2_EPD = 0.5 * cos(nHar*phi[iTrk]-nHar*EPD_EP_east_new) + 0.5 * cos(nHar*phi[iTrk]-nHar*EPD_EP_west_new);
      double v2_sub = (eta[iTrk] > 0)? v2b2 : v2b1; 
      double v1 = cos(phi[iTrk])*100.;
      double a1 = sin(phi[iTrk])*100.;

      pTemp_v2->Fill(1, v2);
      pTemp_v2->Fill(2, v2_EPD);
      pTemp_v2->Fill(3, v2_sub);
      if(eta[iTrk] > 0)Hist_Phi_TPC_east->Fill(phi[iTrk] - TPC_EP_west_new);
      else Hist_Phi_TPC_east->Fill(phi[iTrk] - TPC_EP_east_new);
      if(eta[iTrk] > 0)Hist_Phi_EPD_east->Fill(phi[iTrk]-EPD_EP_west_new);
      Hist_Phi_EPD_west->Fill(phi[iTrk]-EPD_EP_east_new);
      p_v2_Ach->Fill(net_Nch_Asym,v2);

/*  
      if(net_Nch_Asym<=-99) return;
	    int ach_index = 0;
	    if(net_Nch_Asym < (MeanNetChargeAsym - 0.5*RMSNetChargeAsym)) ach_index = 1;
      else if(net_Nch_Asym < (MeanNetChargeAsym - (0.3*RMSNetChargeAsym))) ach_index = 2;
      else if(net_Nch_Asym < (MeanNetChargeAsym + (0.3*RMSNetChargeAsym))) ach_index = 3;
      else if(net_Nch_Asym < (MeanNetChargeAsym + 0.5*RMSNetChargeAsym)) ach_index = 4;
	    else ach_index = 5;
*/
      net_Nch_Asym_new = (charge[iTrk]>0) ?  (double)(nPosLowPt-nNegLowPt-1)/(nPosLowPt+nNegLowPt-1): (double)(nPosLowPt-nNegLowPt+1)/(nPosLowPt+nNegLowPt-1);
	    net_Nch_Asym_xone = (double)(nPosLowPt_xone-nNegLowPt_xone)/(nPosLowPt_xone+nNegLowPt_xone);
	    //cout<<net_Nch_Asym<<", "<<net_Nch_Asym_new<<", "<<net_Nch_Asym_xone<<endl;
      if(net_Nch_Asym<=-99) return;
      if(net_Nch_Asym_new<=-99) return;
	    if(net_Nch_Asym_xone<=-99) return;

	    int ach_index = 0;
	    if(net_Nch_Asym < (MeanNetChargeAsym - RMSNetChargeAsym)) ach_index = 1;
      else if(net_Nch_Asym < (MeanNetChargeAsym - (0.3*RMSNetChargeAsym))) ach_index = 2;
      else if(net_Nch_Asym < (MeanNetChargeAsym + (0.3*RMSNetChargeAsym))) ach_index = 3;
      else if(net_Nch_Asym < (MeanNetChargeAsym + RMSNetChargeAsym)) ach_index = 4;
	    else ach_index = 5;

	    int ach_index_new = 0;
	    if(net_Nch_Asym_new < (MeanNetChargeAsym - RMSNetChargeAsym)) ach_index_new = 1;
      else if(net_Nch_Asym_new < (MeanNetChargeAsym - (0.3*RMSNetChargeAsym))) ach_index_new = 2;
      else if(net_Nch_Asym_new < (MeanNetChargeAsym + (0.3*RMSNetChargeAsym))) ach_index_new = 3;
      else if(net_Nch_Asym_new < (MeanNetChargeAsym + RMSNetChargeAsym)) ach_index_new = 4;
	    else ach_index_new = 5;

	
      v2_mult_pbp->Fill(nTrk, v2);
      Hist_v2_eta->Fill(eta[iTrk], v2);
      Hist_v2_pt->Fill(Pt, v2);
      p_v2_rho2_Rx_pbp->Fill(rho2, Rx, v2);
      //fill cmw

      p_v2_Q2_pbp->Fill(Q2,v2);
      p_v2_EPD_Q2_pbp->Fill(Q2, v2_EPD);
      p_v2_TPC_Q2_pbp->Fill(Q2, v2_sub);
      p_phi_Q2_pbp->Fill(Q2, phi[iTrk]);
      if(eta[iTrk] > 0)p_phi_TPC_east_Q2_pbp->Fill(Q2, phi[iTrk] - TPC_EP_west_new);
      else p_phi_TPC_west_Q2_pbp->Fill(Q2, phi[iTrk] - TPC_EP_east_new);
      if(eta[iTrk] > 0)p_phi_EPD_east_Q2_pbp->Fill(Q2, phi[iTrk] - EPD_EP_west_new);
      else p_phi_EPD_west_Q2_pbp->Fill(Q2, phi[iTrk] - EPD_EP_east_new);

	    p_v2_Q2b_pbp->Fill(Q2b,v2);
	    p_v2_Q2parent_pbp->Fill(Q2_parent,v2);

	    double v2wgt1 = 0, v2wgt2 = 0, v2wgt3 =0, v2wgt4 =0;
  	  double v2wgtbothone_scale = 1, v2wgtbothone_weight = 1;

      if(charge[iTrk]>0) {
        p_v2_pt_pos_Ach->Fill(ach_index,Pt,v2);
        p_v2_pt_pos_Ach_new->Fill(ach_index_new,Pt,v2);
        Hist_pt_pos_Ach_new->Fill(ach_index_new,Pt);
        Hist_pt_pos_Ach->Fill(ach_index,Pt);
        pv2posAchLowPt_pbp->Fill(net_Nch_Asym, v2);
        pv2posAchLowPt_pbp_new->Fill(net_Nch_Asym_new, v2);
	      pv2posAchLowPt_pbp_xone->Fill(net_Nch_Asym_xone, v2);
        p_v2_eta_pt_pos->Fill(eta[iTrk],Pt,v2); 
        for(int j=0; j<10; j++)
		    {
          if((eta[iTrk]>Eta_lo[j])&&(eta[iTrk]<Eta_up[j]))p_v2_Ach_pos_etacut[j]->Fill(ach_etacut[j], v2);
		    //cout<<ach_etacut[j]<<","<<v2<<endl;
		    }

//cout<<net_Nch_Asym<<", "<<net_Nch_Asym_new<<endl;
	      if(ach_index==1)
          {  
            p_v2_eta_pt_pos_1->Fill(eta[iTrk],Pt,v2); 
            double denom1 = get_p_v2_eta_pt_pos_1->GetBinContent(get_p_v2_eta_pt_pos_1->FindBin(eta[iTrk],Pt));
	          double denom2 = get_p_v2_eta_pos_1->GetBinContent(get_p_v2_eta_pos_1->FindBin(eta[iTrk]));
	          double denom3 = get_p_v2_pt_pos_1->GetBinContent(get_p_v2_pt_pos_1->FindBin(Pt));
            if(denom1<=0) v2wgt1 = 0;
	          else v2wgt1 = v2p1/denom1;
	          if(denom2<=0) v2wgt2 = 0;
	          else v2wgt2 = v2p1/denom2;
            if(denom3<=0) v2wgt3 = 0;
            else v2wgt3 = v2p1/denom3;
            v2wgt4 = v2p1/v2;
          }
        else if(ach_index==2)
          {  
            p_v2_eta_pt_pos_2->Fill(eta[iTrk],Pt,v2); 
            double denom1 = get_p_v2_eta_pt_pos_2->GetBinContent(get_p_v2_eta_pt_pos_2->FindBin(eta[iTrk],Pt));
	          double denom2 = get_p_v2_eta_pos_2->GetBinContent(get_p_v2_eta_pos_2->FindBin(eta[iTrk]));
	          double denom3 = get_p_v2_pt_pos_2->GetBinContent(get_p_v2_pt_pos_2->FindBin(Pt));
            if(denom1<=0) v2wgt1 = 0;
	          else v2wgt1 = v2p2/denom1;
	          if(denom2<=0) v2wgt2 = 0;
	          else v2wgt2 = v2p2/denom2;
            if(denom3<=0) v2wgt3 = 0;
            else v2wgt3 = v2p2/denom3;
            v2wgt4 = v2p2/v2;
          }
        else if(ach_index==3)
          {  
            p_v2_eta_pt_pos_3->Fill(eta[iTrk],Pt,v2); 
            double denom1 = get_p_v2_eta_pt_pos_3->GetBinContent(get_p_v2_eta_pt_pos_3->FindBin(eta[iTrk],Pt));
	          double denom2 = get_p_v2_eta_pos_3->GetBinContent(get_p_v2_eta_pos_3->FindBin(eta[iTrk]));
	          double denom3 = get_p_v2_pt_pos_3->GetBinContent(get_p_v2_pt_pos_3->FindBin(Pt));
            if(denom1<=0) v2wgt1 = 0;
	          else v2wgt1 = v2p3/denom1;
	          if(denom2<=0) v2wgt2 = 0;
	          else v2wgt2 = v2p3/denom2;
            if(denom3<=0) v2wgt3 = 0;
            else v2wgt3 = v2p3/denom3;
            v2wgt4 = v2p3/v2;
          }
        if(ach_index==4)
          {  
            p_v2_eta_pt_pos_4->Fill(eta[iTrk],Pt,v2); 
            double denom1 = get_p_v2_eta_pt_pos_4->GetBinContent(get_p_v2_eta_pt_pos_4->FindBin(eta[iTrk],Pt));
	          double denom2 = get_p_v2_eta_pos_4->GetBinContent(get_p_v2_eta_pos_4->FindBin(eta[iTrk]));
	          double denom3 = get_p_v2_pt_pos_4->GetBinContent(get_p_v2_pt_pos_4->FindBin(Pt));
            if(denom1<=0) v2wgt1 = 0;
	          else v2wgt1 = v2p4/denom1;
	          if(denom2<=0) v2wgt2 = 0;
	          else v2wgt2 = v2p4/denom2;
            if(denom3<=0) v2wgt3 = 0;
            else v2wgt3 = v2p4/denom3;
            v2wgt4 = v2p4/v2;
          }
        if(ach_index==5)
          {  
            p_v2_eta_pt_pos_5->Fill(eta[iTrk],Pt,v2); 
            double denom1 = get_p_v2_eta_pt_pos_5->GetBinContent(get_p_v2_eta_pt_pos_5->FindBin(eta[iTrk],Pt));
	          double denom2 = get_p_v2_eta_pos_5->GetBinContent(get_p_v2_eta_pos_5->FindBin(eta[iTrk]));
	          double denom3 = get_p_v2_pt_pos_5->GetBinContent(get_p_v2_pt_pos_5->FindBin(Pt));
            if(denom1<=0) v2wgt1 = 0;
	          else v2wgt1 = v2p5/denom1;
	          if(denom2<=0) v2wgt2 = 0;
	          else v2wgt2 = v2p5/denom2;
            if(denom3<=0) v2wgt3 = 0;
            else v2wgt3 = v2p5/denom3;
            v2wgt4 = v2p5/v2;
          }
          //v2 *= v2wgt;
          
          if(v2wgt1>0)p_v2_pt_pos_Ach_afterwgt1->Fill(ach_index,Pt,v2*v2wgt1);
          if(v2wgt2>0)p_v2_pt_pos_Ach_afterwgt2->Fill(ach_index,Pt,v2*v2wgt2);
          if(v2wgt3>0)p_v2_pt_pos_Ach_afterwgt3->Fill(ach_index,Pt,v2*v2wgt3);
          p_v2_pt_pos_Ach_afterwgt4->Fill(ach_index,Pt,v2*v2wgt4);
          if(particle_type[iTrk]==1){
	    double denom_v2 = get_p_v2_pt_onein->GetBinContent(get_p_v2_pt_onein->FindBin(Pt));
            if(denom_v2<=0)v2wgtbothone_scale =0;
            else v2wgtbothone_scale = get_p_v2_pt_bothin->GetBinContent(get_p_v2_pt_bothin->FindBin(Pt))/denom_v2;
	    double denom_pt = get_h_pt_onein->GetBinContent(get_h_pt_onein->FindBin(Pt));
            if(denom_pt<=0) v2wgtbothone_weight =0;
            else v2wgtbothone_weight = get_h_pt_bothin->GetBinContent(get_h_pt_bothin->FindBin(Pt))/denom_pt;
          }
          if(v2wgtbothone_scale>0)p_v2_pt_pos_Ach_afterwgtbothone1->Fill(ach_index, Pt, v2*v2wgtbothone_scale);
          if(v2wgtbothone_weight>0){p_v2_pt_pos_Ach_afterwgtbothone2->Fill(ach_index, Pt, v2, v2wgtbothone_weight);Hist_pt_pos_Ach_wgt->Fill(ach_index,Pt, v2wgtbothone_weight);}
          if(v2wgtbothone_scale>0 && v2wgtbothone_weight>0)p_v2_pt_pos_Ach_afterwgtbothone3->Fill(ach_index, Pt, v2*v2wgtbothone_scale, v2wgtbothone_weight);
      }
      else {
        p_v2_pt_neg_Ach->Fill(ach_index,Pt,v2);
        p_v2_pt_neg_Ach_new->Fill(ach_index_new,Pt,v2);
        Hist_pt_neg_Ach_new->Fill(ach_index_new,Pt);
        Hist_pt_neg_Ach->Fill(ach_index,Pt);
        pv2negAchLowPt_pbp->Fill(net_Nch_Asym, v2);
        pv2negAchLowPt_pbp_new->Fill(net_Nch_Asym_new, v2);
        pv2negAchLowPt_pbp_xone->Fill(net_Nch_Asym_xone, v2);
        p_v2_eta_pt_neg->Fill(eta[iTrk],Pt,v2);
        for(int j=0; j<10; j++){if((eta[iTrk]>Eta_lo[j])&&(eta[iTrk]<Eta_up[j]))p_v2_Ach_neg_etacut[j]->Fill(ach_etacut[j], v2);}

        if(ach_index==1)
          {  
            p_v2_eta_pt_neg_1->Fill(eta[iTrk],Pt,v2); 
            double denom1 = get_p_v2_eta_pt_neg_1->GetBinContent(get_p_v2_eta_pt_neg_1->FindBin(eta[iTrk],Pt));
	          double denom2 = get_p_v2_eta_neg_1->GetBinContent(get_p_v2_eta_neg_1->FindBin(eta[iTrk]));
	          double denom3 = get_p_v2_pt_neg_1->GetBinContent(get_p_v2_pt_neg_1->FindBin(Pt));
            if(denom1<=0) v2wgt1 = 0;
	          else v2wgt1 = v2n1/denom1;
	          if(denom2<=0) v2wgt2 = 0;
	          else v2wgt2 = v2n1/denom2;
            if(denom3<=0) v2wgt3 = 0;
            else v2wgt3 = v2n1/denom3;
            v2wgt4 = v2n1/v2;
          }      
        else if(ach_index==2)
          {  
            p_v2_eta_pt_neg_2->Fill(eta[iTrk],Pt,v2); 
            double denom1 = get_p_v2_eta_pt_neg_2->GetBinContent(get_p_v2_eta_pt_neg_2->FindBin(eta[iTrk],Pt));
	          double denom2 = get_p_v2_eta_neg_2->GetBinContent(get_p_v2_eta_neg_2->FindBin(eta[iTrk]));
	          double denom3 = get_p_v2_pt_neg_2->GetBinContent(get_p_v2_pt_neg_2->FindBin(Pt));
            if(denom1<=0) v2wgt1 = 0;
	          else v2wgt1 = v2n2/denom1;
	          if(denom2<=0) v2wgt2 = 0;
	          else v2wgt2 = v2n2/denom2;
            if(denom3<=0) v2wgt3 = 0;
            else v2wgt3 = v2n2/denom3;
            v2wgt4 = v2n2/v2;
          }  
        else if(ach_index==3)
          {  
            p_v2_eta_pt_neg_3->Fill(eta[iTrk],Pt,v2); 
            double denom1 = get_p_v2_eta_pt_neg_3->GetBinContent(get_p_v2_eta_pt_neg_3->FindBin(eta[iTrk],Pt));
	          double denom2 = get_p_v2_eta_neg_3->GetBinContent(get_p_v2_eta_neg_3->FindBin(eta[iTrk]));
	          double denom3 = get_p_v2_pt_neg_3->GetBinContent(get_p_v2_pt_neg_3->FindBin(Pt));
            if(denom1<=0) v2wgt1 = 0;
	          else v2wgt1 = v2n3/denom1;
	          if(denom2<=0) v2wgt2 = 0;
	          else v2wgt2 = v2n3/denom2;
            if(denom3<=0) v2wgt3 = 0;
            else v2wgt3 = v2n3/denom3;
            v2wgt4 = v2n3/v2;
          } 
        else if(ach_index==4)
          {  
            p_v2_eta_pt_neg_4->Fill(eta[iTrk],Pt,v2); 
            double denom1 = get_p_v2_eta_pt_neg_4->GetBinContent(get_p_v2_eta_pt_neg_4->FindBin(eta[iTrk],Pt));
	          double denom2 = get_p_v2_eta_neg_4->GetBinContent(get_p_v2_eta_neg_4->FindBin(eta[iTrk]));
	          double denom3 = get_p_v2_pt_neg_4->GetBinContent(get_p_v2_pt_neg_4->FindBin(Pt));
            if(denom1<=0) v2wgt1 = 0;
	          else v2wgt1 = v2n4/denom1;
	          if(denom2<=0) v2wgt2 = 0;
	          else v2wgt2 = v2n4/denom2;
            if(denom3<=0) v2wgt3 = 0;
            else v2wgt3 = v2n4/denom3;
            v2wgt4 = v2n4/v2;
          } 
        else if(ach_index==5)
          {  
            p_v2_eta_pt_neg_5->Fill(eta[iTrk],Pt,v2); 
            double denom1 = get_p_v2_eta_pt_neg_5->GetBinContent(get_p_v2_eta_pt_neg_5->FindBin(eta[iTrk],Pt));
	          double denom2 = get_p_v2_eta_neg_5->GetBinContent(get_p_v2_eta_neg_5->FindBin(eta[iTrk]));
	          double denom3 = get_p_v2_pt_neg_5->GetBinContent(get_p_v2_pt_neg_5->FindBin(Pt));
            if(denom1<=0) v2wgt1 = 0;
	          else v2wgt1 = v2n5/denom1;
	          if(denom2<=0) v2wgt2 = 0;
	          else v2wgt2 = v2n5/denom2;
            if(denom3<=0) v2wgt3 = 0;
            else v2wgt3 = v2n5/denom3;
            v2wgt4 = v2n5/v2;
          }
	//cout<<"Pt: "<<Pt<<", wgt:"<<v2wgt3<<"v2, "<<v2<<", rescaled v2:"<<v2*v2wgt3<<endl;
        if(v2wgt1>0)p_v2_pt_neg_Ach_afterwgt1->Fill(ach_index,Pt,v2*v2wgt1);
        if(v2wgt2>0)p_v2_pt_neg_Ach_afterwgt2->Fill(ach_index,Pt,v2*v2wgt2);
        if(v2wgt3>0)p_v2_pt_neg_Ach_afterwgt3->Fill(ach_index,Pt,v2*v2wgt3);
        p_v2_pt_neg_Ach_afterwgt4->Fill(ach_index,Pt,v2*v2wgt4);

          if(particle_type[iTrk]==1){
            double denom_v2 = get_p_v2_pt_onein->GetBinContent(get_p_v2_pt_onein->FindBin(Pt));
            if(denom_v2<=0)v2wgtbothone_scale =0;
            else v2wgtbothone_scale = get_p_v2_pt_bothin->GetBinContent(get_p_v2_pt_bothin->FindBin(Pt))/denom_v2;
            double denom_pt = get_h_pt_onein->GetBinContent(get_h_pt_onein->FindBin(Pt));
            if(denom_pt<=0) v2wgtbothone_weight =0;
            else v2wgtbothone_weight = get_h_pt_bothin->GetBinContent(get_h_pt_bothin->FindBin(Pt))/denom_pt;
          }

         if(v2wgtbothone_scale>0)p_v2_pt_neg_Ach_afterwgtbothone1->Fill(ach_index, Pt, v2*v2wgtbothone_scale);
         if(v2wgtbothone_weight>0){p_v2_pt_neg_Ach_afterwgtbothone2->Fill(ach_index, Pt, v2, v2wgtbothone_weight);Hist_pt_neg_Ach_wgt->Fill(ach_index,Pt,v2wgtbothone_weight);}
         if(v2wgtbothone_scale>0 && (v2wgtbothone_weight>0))p_v2_pt_neg_Ach_afterwgtbothone3->Fill(ach_index, Pt, v2*v2wgtbothone_scale, v2wgtbothone_weight);
      }

/*
      if(charge[iTrk]>0) {
        if(ach_index==1){
          p_v2_Q2_pt_pos_Ach1->Fill(Q2,Pt,v2);
          Hist_Q2_pt_pos_Ach1->Fill(Q2,Pt);
          p_v2_Q2parent_pt_pos_Ach1->Fill(Q2_parent,Pt,v2);
          Hist_Q2parent_pt_pos_Ach1->Fill(Q2_parent,Pt);
        }
        if(ach_index==2){
          p_v2_Q2_pt_pos_Ach2->Fill(Q2,Pt,v2);
          Hist_Q2_pt_pos_Ach2->Fill(Q2,Pt);
          p_v2_Q2parent_pt_pos_Ach2->Fill(Q2_parent,Pt,v2);
          Hist_Q2parent_pt_pos_Ach2->Fill(Q2_parent,Pt);
        }
        if(ach_index==3){
          p_v2_Q2_pt_pos_Ach3->Fill(Q2,Pt,v2);
          Hist_Q2_pt_pos_Ach3->Fill(Q2,Pt);
          p_v2_Q2parent_pt_pos_Ach3->Fill(Q2_parent,Pt,v2);
          Hist_Q2parent_pt_pos_Ach3->Fill(Q2_parent,Pt);
        }
        if(ach_index==4){
          p_v2_Q2_pt_pos_Ach4->Fill(Q2,Pt,v2);
          Hist_Q2_pt_pos_Ach4->Fill(Q2,Pt);
          p_v2_Q2parent_pt_pos_Ach4->Fill(Q2_parent,Pt,v2);
          Hist_Q2parent_pt_pos_Ach4->Fill(Q2_parent,Pt);
        }
        if(ach_index==5){
          p_v2_Q2_pt_pos_Ach5->Fill(Q2,Pt,v2);
          Hist_Q2_pt_pos_Ach5->Fill(Q2,Pt);
          p_v2_Q2parent_pt_pos_Ach5->Fill(Q2_parent,Pt,v2);
          Hist_Q2parent_pt_pos_Ach5->Fill(Q2_parent,Pt);
        }
      }
      else{
        if(ach_index==1){
          p_v2_Q2_pt_neg_Ach1->Fill(Q2,Pt,v2);
          Hist_Q2_pt_neg_Ach1->Fill(Q2,Pt);
          p_v2_Q2parent_pt_neg_Ach1->Fill(Q2_parent,Pt,v2);
          Hist_Q2parent_pt_neg_Ach1->Fill(Q2_parent,Pt);
        }
        if(ach_index==2){
          p_v2_Q2_pt_neg_Ach2->Fill(Q2,Pt,v2);
          Hist_Q2_pt_neg_Ach2->Fill(Q2,Pt);
          p_v2_Q2parent_pt_neg_Ach2->Fill(Q2_parent,Pt,v2);
          Hist_Q2parent_pt_neg_Ach2->Fill(Q2_parent,Pt);
        }
        if(ach_index==3){
          p_v2_Q2_pt_neg_Ach3->Fill(Q2,Pt,v2);
          Hist_Q2_pt_neg_Ach3->Fill(Q2,Pt);
          p_v2_Q2parent_pt_neg_Ach3->Fill(Q2_parent,Pt,v2);
          Hist_Q2parent_pt_neg_Ach3->Fill(Q2_parent,Pt);
        }
        if(ach_index==4){
          p_v2_Q2_pt_neg_Ach4->Fill(Q2,Pt,v2);
          Hist_Q2_pt_neg_Ach4->Fill(Q2,Pt);
          p_v2_Q2parent_pt_neg_Ach4->Fill(Q2_parent,Pt,v2);
          Hist_Q2parent_pt_neg_Ach4->Fill(Q2_parent,Pt);
        }
        if(ach_index==5){
          p_v2_Q2_pt_neg_Ach5->Fill(Q2,Pt,v2);
          Hist_Q2_pt_neg_Ach5->Fill(Q2,Pt);
          p_v2_Q2parent_pt_neg_Ach5->Fill(Q2_parent,Pt,v2);
          Hist_Q2parent_pt_neg_Ach5->Fill(Q2_parent,Pt);
        }
      }
  */

      if(opt_pair==0)continue;

      for (int jTrk = iTrk+1; jTrk < nTrk; jTrk++){
        if(pt[jTrk]<pt_lo || pt[jTrk]>pt_up) continue;
	if(eta[jTrk]>Eta_ESE_Cut)continue;
				TLorentzVector lA; lA.SetPxPyPzE(pt[iTrk] *cos(phi[iTrk]),pt[iTrk] *sin(phi[iTrk]),pt[iTrk] *sinh(eta[iTrk]), sqrt(fMass*fMass+pt[iTrk]*pt[iTrk]*cosh(eta[iTrk])*cosh(eta[iTrk])));
				TLorentzVector lB; lB.SetPxPyPzE(pt[jTrk] *cos(phi[jTrk]),pt[jTrk] *sin(phi[jTrk]),pt[jTrk] *sinh(eta[jTrk]), sqrt(fMass*fMass+pt[jTrk]*pt[jTrk]*cosh(eta[jTrk])*cosh(eta[jTrk])));
				double phi_parent = (lA+lB).Phi();
        double pairInvMass = (lA+lB).M();
        double pt_parent  = (lA+lB).Pt();
        float eta_parent = (lA+lB).Eta();
				if(charge[iTrk]*charge[jTrk]<0) Hist_pairInvMass_os->Fill(pairInvMass);
				if(charge[iTrk]*charge[jTrk]>0) Hist_pairInvMass_ss->Fill(pairInvMass);
        v2_parent = (cos(nHar*phi_parent))*100;
        double v12 = cos(phi[jTrk])*100.;
        double a12 = sin(phi[jTrk])*100.;
        Hist_v2parent_eta->Fill(eta_parent, v2_parent);
        Hist_v2parent_pt->Fill(pt_parent, v2_parent);
        Hist_parentv2->Fill(v2_parent);
        p_v2parent_Q2_pbp->Fill(Q2,v2_parent);
				p_v2parent_Q2parent_pbp->Fill(Q2_parent,v2_parent);
        //fill cmw parent
        p_v2parent_Ach->Fill(net_Nch_Asym,v2_parent);
        //fill cme observables
        gamma = cos(phi[iTrk]+phi[jTrk])*100.;
        delta = cos(phi[iTrk]-phi[jTrk])*100.;
	      gammab = fabs(sin(phi[iTrk]+phi[jTrk])*100.);
	      deltab = fabs(sin(phi[iTrk]-phi[jTrk])*100.);
        if(charge[iTrk]*charge[jTrk]<0){ //os
          p_parity->Fill(1, gamma);
          p_delta->Fill(1, delta);
          p_parityb->Fill(1, gammab);
          p_deltab->Fill(1, deltab);
          p_v1v1->Fill(1, v1 * v12);
          p_a1a1->Fill(1, a1 * a12);
          p_parity_q2->Fill(1, Q2, gamma);
          p_delta_q2->Fill(1, Q2, delta);
          p_v1v1_q2->Fill(1, Q2, v1 * v12);
          p_a1a1_q2->Fill(1, Q2, a1 * a12);
          p_parity_q2parent->Fill(1, Q2_parent, gamma);
          p_delta_q2parent->Fill(1, Q2_parent, delta);
          p_v1v1_q2parent->Fill(1, Q2_parent, v1 * v12);
          p_a1a1_q2parent->Fill(1, Q2_parent, a1 * a12);
        }
        else if(charge[iTrk]*charge[jTrk]>0){ //ss
          p_parity->Fill(2, gamma);
          p_delta->Fill(2, delta);
          p_parityb->Fill(2, gammab);
          p_deltab->Fill(2, deltab);
          p_v1v1->Fill(2, v1 * v12);
          p_a1a1->Fill(2, a1 * a12);
          p_parity_q2->Fill(2, Q2, gamma);
          p_delta_q2->Fill(2, Q2, delta);
          p_v1v1_q2->Fill(2, Q2, v1 * v12);
          p_a1a1_q2->Fill(2, Q2, a1 * a12);
          p_parity_q2parent->Fill(2, Q2_parent, gamma);
          p_delta_q2parent->Fill(2, Q2_parent, delta);
          p_v1v1_q2parent->Fill(2, Q2_parent, v1 * v12);
          p_a1a1_q2parent->Fill(2, Q2_parent, a1 * a12);
        }
        if(charge[iTrk]>0 && charge[jTrk]>0){ //pp
          p_parity->Fill(3, gamma);
          p_delta->Fill(3, delta);
          p_parityb->Fill(3, gammab);
          p_deltab->Fill(3, deltab);
          p_v1v1->Fill(3, v1 * v12);
          p_a1a1->Fill(3, a1 * a12);
          p_parity_q2->Fill(3, Q2, gamma);
          p_delta_q2->Fill(3, Q2, delta);
          p_v1v1_q2->Fill(3, Q2, v1 * v12);
          p_a1a1_q2->Fill(3, Q2, a1 * a12);
          p_parity_q2parent->Fill(3, Q2_parent, gamma);
          p_delta_q2parent->Fill(3, Q2_parent, delta);
          p_v1v1_q2parent->Fill(3, Q2_parent, v1 * v12);
          p_a1a1_q2parent->Fill(3, Q2_parent, a1 * a12);
        }
        else if(charge[iTrk]<0 && charge[jTrk]<0){ //nn
          p_parity->Fill(4, gamma);
          p_delta->Fill(4, delta);
          p_parityb->Fill(4, gammab);
          p_deltab->Fill(4, deltab);
          p_v1v1->Fill(4, v1 * v12);
          p_a1a1->Fill(4, a1 * a12);
          p_parity_q2->Fill(4, Q2, gamma);
          p_delta_q2->Fill(4, Q2, delta);
          p_v1v1_q2->Fill(4, Q2, v1 * v12);
          p_a1a1_q2->Fill(4, Q2, a1 * a12);
          p_parity_q2parent->Fill(4, Q2_parent, gamma);
          p_delta_q2parent->Fill(4, Q2_parent, delta);
          p_v1v1_q2parent->Fill(4, Q2_parent, v1 * v12);
          p_a1a1_q2parent->Fill(4, Q2_parent, a1 * a12);
        }

	mparent++;
	v2_parentsum+=v2_parent;
  meanpt_parent+=pt_parent;

/*
        if(net_Nch_Asym<=-99) return;
	      int ach_index = 0;
      if(net_Nch_Asym < (MeanNetChargeAsym - (0.5*RMSNetChargeAsym))) ach_index = 1;
      else if(net_Nch_Asym < (MeanNetChargeAsym - (0.3*RMSNetChargeAsym))) ach_index = 2;
      else if(net_Nch_Asym < (MeanNetChargeAsym + (0.3*RMSNetChargeAsym))) ach_index = 3;
      else if(net_Nch_Asym < (MeanNetChargeAsym + (0.5*RMSNetChargeAsym))) ach_index = 4;
      else if (net_Nch_Asym < (MeanNetChargeAsym + (RMSNetChargeAsym)))ach_index = 5;
*/
/*
        if(net_Nch_Asym<=-99) return;
	int ach_index = 0;
	if(net_Nch_Asym < (MeanNetChargeAsym - RMSNetChargeAsym)) ach_index = 1;
        else if(net_Nch_Asym < (MeanNetChargeAsym - (0.3*RMSNetChargeAsym))) ach_index = 2;
        else if(net_Nch_Asym < (MeanNetChargeAsym + (0.3*RMSNetChargeAsym))) ach_index = 3;
        else if(net_Nch_Asym < (MeanNetChargeAsym + RMSNetChargeAsym)) ach_index = 4;
	else ach_index = 5;

        if(charge[iTrk]>0 && charge[jTrk]>0) {
                if(ach_index==1){
                        p_v2parent_Q2_pt_pos_Ach1->Fill(Q2,pt_parent,v2_parent);
                        Hist_Q2_ptparent_pos_Ach1->Fill(Q2,pt_parent);
                        p_v2parent_Q2parent_pt_pos_Ach1->Fill(Q2_parent,pt_parent,v2_parent);
                        Hist_Q2parent_ptparent_pos_Ach1->Fill(Q2_parent,pt_parent);
                }
                if(ach_index==2){
                        p_v2parent_Q2_pt_pos_Ach2->Fill(Q2,pt_parent,v2_parent);
                        Hist_Q2_ptparent_pos_Ach2->Fill(Q2,pt_parent);
                        p_v2parent_Q2parent_pt_pos_Ach2->Fill(Q2_parent,pt_parent,v2_parent);
                        Hist_Q2parent_ptparent_pos_Ach2->Fill(Q2_parent,pt_parent);
                }
                if(ach_index==3){
                        p_v2parent_Q2_pt_pos_Ach3->Fill(Q2,pt_parent,v2_parent);
                        Hist_Q2_ptparent_pos_Ach3->Fill(Q2,pt_parent);
                        p_v2parent_Q2parent_pt_pos_Ach3->Fill(Q2_parent,pt_parent,v2_parent);
                        Hist_Q2parent_ptparent_pos_Ach3->Fill(Q2_parent,pt_parent);
                }
                if(ach_index==4){
                        p_v2parent_Q2_pt_pos_Ach4->Fill(Q2,pt_parent,v2_parent);
                        Hist_Q2_ptparent_pos_Ach4->Fill(Q2,pt_parent);
                        p_v2parent_Q2parent_pt_pos_Ach4->Fill(Q2_parent,pt_parent,v2_parent);
                        Hist_Q2parent_ptparent_pos_Ach4->Fill(Q2_parent,pt_parent);
                }
                if(ach_index==5){
                        p_v2parent_Q2_pt_pos_Ach5->Fill(Q2,pt_parent,v2_parent);
                        Hist_Q2_ptparent_pos_Ach5->Fill(Q2,pt_parent);
                        p_v2parent_Q2parent_pt_pos_Ach5->Fill(Q2_parent,pt_parent,v2_parent);
                        Hist_Q2parent_ptparent_pos_Ach5->Fill(Q2_parent,pt_parent);
                }

        }
        else if(charge[iTrk]<0&&charge[jTrk]<0){
                if(ach_index==1){
                        p_v2parent_Q2_pt_neg_Ach1->Fill(Q2,pt_parent,v2_parent);
                        Hist_Q2_ptparent_neg_Ach1->Fill(Q2,pt_parent);
                        p_v2parent_Q2parent_pt_neg_Ach1->Fill(Q2_parent,pt_parent,v2_parent);
                        Hist_Q2parent_ptparent_neg_Ach1->Fill(Q2_parent,pt_parent);
                }
                if(ach_index==2){
                        p_v2parent_Q2_pt_neg_Ach2->Fill(Q2,pt_parent,v2_parent);
                        Hist_Q2_ptparent_neg_Ach2->Fill(Q2,pt_parent);
                        p_v2parent_Q2parent_pt_neg_Ach2->Fill(Q2_parent,pt_parent,v2_parent);
                        Hist_Q2parent_ptparent_neg_Ach2->Fill(Q2_parent,pt_parent);
                }
                if(ach_index==3){
                        p_v2parent_Q2_pt_neg_Ach3->Fill(Q2,pt_parent,v2_parent);
                        Hist_Q2_ptparent_neg_Ach3->Fill(Q2,pt_parent);
                        p_v2parent_Q2parent_pt_neg_Ach3->Fill(Q2_parent,pt_parent,v2_parent);
                        Hist_Q2parent_ptparent_neg_Ach3->Fill(Q2_parent,pt_parent);
                }
                if(ach_index==4){
                        p_v2parent_Q2_pt_neg_Ach4->Fill(Q2,pt_parent,v2_parent);
                        Hist_Q2_ptparent_neg_Ach4->Fill(Q2,pt_parent);
                        p_v2parent_Q2parent_pt_neg_Ach4->Fill(Q2_parent,pt_parent,v2_parent);
                        Hist_Q2parent_ptparent_neg_Ach4->Fill(Q2_parent,pt_parent);
                }
                if(ach_index==5){
                        p_v2parent_Q2_pt_neg_Ach5->Fill(Q2,pt_parent,v2_parent);
                        Hist_Q2_ptparent_neg_Ach5->Fill(Q2,pt_parent);
                        p_v2parent_Q2parent_pt_neg_Ach5->Fill(Q2_parent,pt_parent,v2_parent);
                        Hist_Q2parent_ptparent_neg_Ach5->Fill(Q2_parent,pt_parent);
                }
        }        
*/
      }//jTrk 
      
    }//iTrk

    meanv2parent_q2out->Fill(q2out, v2_parentsum/(float)mparent);
    meanv2parent_q2in->Fill(q2in, v2_parentsum/(float)mparent);
    meanv2parent_q2parent->Fill(Q2_parent, v2_parentsum/(float)mparent);
    meanv2_q2parent->Fill(Q2_parent, v2mean);

    meanv2parentmvb_q2out->Fill(q2out, v2_parentsum/(float)mparent - v2_one_mean);
    meanv2parentmvb_q2in->Fill(q2in, v2_parentsum/(float)mparent - v2_one_mean);
    meanv2parentmvb_q2parent->Fill(Q2_parent, v2_parentsum/(float)mparent - v2_one_mean); 
    meanv2mvb_q2parent->Fill(Q2_parent, v2mean - v2_one_mean);

    meanpt_q2->Fill(q2in, ptmean);
    meanpt_q2parent->Fill(Q2_parent, ptmean);
    meanptparent_q2->Fill(q2in, meanpt_parent/(float)mparent);
    meanptparent_q2parent->Fill(Q2_parent, meanpt_parent/(float)mparent);
    meanptmptb_q2->Fill(q2in, ptmean-ptb);
    meanptmptb_q2parent->Fill(Q2_parent, ptmean-ptb);

    p_v2_Q2->Fill(Q2, pTemp_v2->GetBinContent(1));
    p_v2_EPD_Q2->Fill(Q2, pTemp_v2->GetBinContent(2));
    p_v2_TPC_Q2->Fill(Q2, pTemp_v2->GetBinContent(3));

    pTemp_v2->Reset();

  } // evt
  //----------------
  // done
  //----------------
  //cout<<rhs1->GetBinContent(50)<<", "<<pv2negAchLowPt->GetBinContent(50)-pv2posAchLowPt->GetBinContent(50)<<endl;

//name the output and write histograms//

  TFile* f = new TFile("cen5.simpleBW.root", "RECREATE");
  f->cd();
    hXYEmisPoint->Scale(1./nEvt);
    hXYEmisPoint->Write();
    for (int i = 0; i < 9; ++i) {
      pChargeXYEmisPoint[i]->Write();
    }
    hAch->Write();
    hPt ->Write();
    hPt_wgt ->Write();
    hEta->Write();
    hPhi->Write();
    hV2IntPro->Write();
    for (int i=0; i<1; ++i){
      fMultEvt[i]->Write();
      v2ptPos[i]->Write();
      v2ptNeg[i]->Write();
      hPtspecPos[i]->Write();
      hPtspecNeg[i]->Write();
    }  
    fMultCheck->Write();
    fLccCheck->Write();
    Hist_netChAsym_bin->Write();
    pv2posAch->Write();
    pv2negAch->Write();
    pv2posAchLowPt->Write();
    pv2negAchLowPt->Write();
    pv2posAchLowPt_pbp->Write();
    pv2negAchLowPt_pbp->Write();
    pv2posAchLowPt_pbp_new->Write();
    pv2negAchLowPt_pbp_new->Write();
    pv2posAchLowPt_pbp_xone->Write();
    pv2negAchLowPt_pbp_xone->Write();
    pv2posAchLowPtNWgt->Write();
    pv2negAchLowPtNWgt->Write();
    pv2posAchNWgt->Write();
    pv2negAchNWgt->Write();
    pAch_nSwitchCMW->Write();
    Hist_ach_full->Write();

    for(int j=0;j<20;j++){
      p_v2_Ach_pos_etacut[j]->Write();
      p_v2_Ach_neg_etacut[j]->Write();
      hist_ach[j]->Write();
    }

    
p_v2_eta_pt_pos_1->Write();
p_v2_eta_pt_neg_1->Write();
p_v2_eta_pt_pos_2->Write();
p_v2_eta_pt_neg_2->Write();
p_v2_eta_pt_pos_3->Write();
p_v2_eta_pt_neg_3->Write();
p_v2_eta_pt_pos_4->Write();
p_v2_eta_pt_neg_4->Write();
p_v2_eta_pt_pos_5->Write();
p_v2_eta_pt_neg_5->Write();
p_v2_eta_pt_pos->Write();
p_v2_eta_pt_neg->Write();
    //ESE results/
  Hist_Q->Write();
  Hist_Q2->Write();
  Hist_Q2b->Write();
  Hist_RefMult_Q2->Write(); 
  p_RefMult_Q2->Write(); 
  Hist_Q2_parent->Write();
  Hist_RefMult_Q2_parent->Write(); 
  p_RefMult_parentQ2->Write(); 
  p_cos_Q2_parent->Write();
  p_v2_Ach->Write();
  p_v2parent_Ach->Write();
  Hist_pt_pos_Ach->Write();
  Hist_pt_neg_Ach->Write();
  Hist_pt_pos_Ach_new->Write();
  Hist_pt_neg_Ach_new->Write();
  Hist_pt_pos_Ach_wgt->Write();
  Hist_pt_neg_Ach_wgt->Write();
  p_v2_pt_pos_Ach->Write();
  p_v2_pt_neg_Ach->Write();
  p_v2_pt_pos_Ach_new->Write();
  p_v2_pt_neg_Ach_new->Write();

  p_v2_pt_pos_Ach_afterwgt1->Write();
  p_v2_pt_pos_Ach_afterwgt2->Write();
  p_v2_pt_pos_Ach_afterwgt3->Write();
  p_v2_pt_pos_Ach_afterwgt4->Write();
  p_v2_pt_neg_Ach_afterwgt1->Write();
  p_v2_pt_neg_Ach_afterwgt2->Write();
  p_v2_pt_neg_Ach_afterwgt3->Write();
  p_v2_pt_neg_Ach_afterwgt4->Write();

  p_v2_pt_pos_Ach_afterwgtbothone1->Write();
  p_v2_pt_neg_Ach_afterwgtbothone1->Write();
  p_v2_pt_pos_Ach_afterwgtbothone2->Write();
  p_v2_pt_neg_Ach_afterwgtbothone2->Write();
  p_v2_pt_pos_Ach_afterwgtbothone3->Write();
  p_v2_pt_neg_Ach_afterwgtbothone3->Write();

  Hist_pairInvMass_os->Write();
  Hist_pairInvMass_ss->Write();
  p_v2_Q2_pt_pos_Ach1->Write(); 
  Hist_Q2_pt_pos_Ach1->Write();
  p_v2_Q2parent_pt_pos_Ach1->Write();
  Hist_Q2_ptparent_pos_Ach1->Write();
  p_v2parent_Q2_pt_pos_Ach1->Write();
  Hist_Q2parent_pt_pos_Ach1->Write();
  p_v2parent_Q2parent_pt_pos_Ach1->Write(); 
  Hist_Q2parent_ptparent_pos_Ach1->Write();

  pt_eta->Write();
  mult_ach->Write();  
  ptmean_ach->Write(); 
  ptmeanp_ach->Write();
  ptmeann_ach->Write();
  etamean_ach->Write();
  etameanp_ach->Write();
  etameann_ach->Write();
  
  Hist_dpt_deta->Write();
 
  v2_mult->Write();
  v2_mult_pbp->Write();
  p_v2_Q2_pt_neg_Ach1->Write();
  Hist_Q2_pt_neg_Ach1->Write();
  p_v2_Q2parent_pt_neg_Ach1->Write();
  Hist_Q2_ptparent_neg_Ach1->Write();
  p_v2parent_Q2_pt_neg_Ach1->Write();
  Hist_Q2parent_pt_neg_Ach1->Write();
  p_v2parent_Q2parent_pt_neg_Ach1->Write();
  Hist_Q2parent_ptparent_neg_Ach1->Write();
  p_v2_Q2_pt_pos_Ach2->Write(); 
  Hist_Q2_pt_pos_Ach2->Write();
  p_v2_Q2parent_pt_pos_Ach2->Write();
  Hist_Q2_ptparent_pos_Ach2->Write();
  p_v2parent_Q2_pt_pos_Ach2->Write();
  Hist_Q2parent_pt_pos_Ach2->Write();
  p_v2parent_Q2parent_pt_pos_Ach2->Write(); 
  Hist_Q2parent_ptparent_pos_Ach2->Write();
  p_v2_Q2_pt_neg_Ach2->Write();
  Hist_Q2_pt_neg_Ach2->Write();
  p_v2_Q2parent_pt_neg_Ach2->Write();
  Hist_Q2_ptparent_neg_Ach2->Write();
  p_v2parent_Q2_pt_neg_Ach2->Write();
  Hist_Q2parent_pt_neg_Ach2->Write();
  p_v2parent_Q2parent_pt_neg_Ach2->Write();
  Hist_Q2parent_ptparent_neg_Ach2->Write();
  p_v2_Q2_pt_pos_Ach3->Write(); 
  Hist_Q2_pt_pos_Ach3->Write();
  p_v2_Q2parent_pt_pos_Ach3->Write();
  Hist_Q2_ptparent_pos_Ach3->Write();
  p_v2parent_Q2_pt_pos_Ach3->Write();
  Hist_Q2parent_pt_pos_Ach3->Write();
  p_v2parent_Q2parent_pt_pos_Ach3->Write(); 
  Hist_Q2parent_ptparent_pos_Ach3->Write();
  p_v2_Q2_pt_neg_Ach3->Write();
  Hist_Q2_pt_neg_Ach3->Write();
  p_v2_Q2parent_pt_neg_Ach3->Write();
  Hist_Q2_ptparent_neg_Ach3->Write();
  p_v2parent_Q2_pt_neg_Ach3->Write();
  Hist_Q2parent_pt_neg_Ach3->Write();
  p_v2parent_Q2parent_pt_neg_Ach3->Write();
  Hist_Q2parent_ptparent_neg_Ach3->Write();
  p_v2_Q2_pt_pos_Ach4->Write(); 
  Hist_Q2_pt_pos_Ach4->Write();
  p_v2_Q2parent_pt_pos_Ach4->Write();
  Hist_Q2_ptparent_pos_Ach4->Write();
  p_v2parent_Q2_pt_pos_Ach4->Write();
  Hist_Q2parent_pt_pos_Ach4->Write();
  p_v2parent_Q2parent_pt_pos_Ach4->Write(); 
  Hist_Q2parent_ptparent_pos_Ach4->Write();
  p_v2_Q2_pt_neg_Ach4->Write();
  Hist_Q2_pt_neg_Ach4->Write();
  p_v2_Q2parent_pt_neg_Ach4->Write();
  Hist_Q2_ptparent_neg_Ach4->Write();
  p_v2parent_Q2_pt_neg_Ach4->Write();
  Hist_Q2parent_pt_neg_Ach4->Write();
  p_v2parent_Q2parent_pt_neg_Ach4->Write();
  Hist_Q2parent_ptparent_neg_Ach4->Write();
  p_v2_Q2_pt_pos_Ach5->Write(); 
  Hist_Q2_pt_pos_Ach5->Write();
  p_v2_Q2parent_pt_pos_Ach5->Write();
  Hist_Q2_ptparent_pos_Ach5->Write();
  p_v2parent_Q2_pt_pos_Ach5->Write();
  Hist_Q2parent_pt_pos_Ach5->Write();
  p_v2parent_Q2parent_pt_pos_Ach5->Write(); 
  Hist_Q2parent_ptparent_pos_Ach5->Write();
  p_v2_Q2_pt_neg_Ach5->Write();
  Hist_Q2_pt_neg_Ach5->Write();
  p_v2_Q2parent_pt_neg_Ach5->Write();
  Hist_Q2_ptparent_neg_Ach5->Write();
  p_v2parent_Q2_pt_neg_Ach5->Write();
  Hist_Q2parent_pt_neg_Ach5->Write();
  p_v2parent_Q2parent_pt_neg_Ach5->Write();
  Hist_Q2parent_ptparent_neg_Ach5->Write();
  Hist_v2_eta->Write();
  Hist_v2_pt->Write();
  Hist_v2parent_eta->Write();
  Hist_v2parent_pt->Write();
  Hist_parentv2->Write();
  p_v2_Q2parent_pbp->Write();
  p_v2_Q2_pbp->Write();
  p_v2_TPC_Q2_pbp->Write();
  p_v2_EPD_Q2_pbp->Write();
  p_v2_Q2->Write();
  p_v2_TPC_Q2->Write();
  p_v2_EPD_Q2->Write();
  p_v2_Q2b_pbp->Write();
  p_v2parent_Q2parent_pbp->Write(); 
  p_v2parent_Q2_pbp->Write();
  h_pt_one->Write();
  h_pt_both->Write();
  p_v2_pt_one->Write();
  p_v2_pt_both->Write();
  p_v2_pt_miss->Write();
  p_v2_eta_one->Write();
  p_v2_eta_both->Write();
  p_v2_eta_miss->Write();
  hist_eta_pt_both->Write();
  hist_eta_pt_one->Write();
  p_v2_eta_pt_both->Write();
  p_v2_eta_pt_one->Write();
  rhs->Write();
  rhs1->Write();
v2_onep_Ach->Write();
v2_onen_Ach->Write();
v2_both_Ach->Write();
v2_one_Ach ->Write();
mult_both_Ach->Write();
mult_a_Ach ->Write();
mult_maboth_Ach->Write();
dv2_both_Ach->Write();
meanv2_v2a->Write();
meanv2_v2b->Write();
dptab_dv2ab->Write();
v2a_v2b->Write();
v2b_v2a->Write();
v2a_q2out->Write();
v2b_q2out->Write();
v2a_q2in->Write();
v2b_q2in->Write();
meanv2_q2in->Write();
meanv2mvb_q2in->Write();
meanv2_q2out->Write();
meanv2mvb_q2out->Write();
meanv2parent_q2out->Write();
hist_v2a_v2b->Write();
Hist_dptab_dv2ab->Write();
meanv2parent_q2in->Write();
meanv2parent_q2parent->Write();
meanv2_q2parent->Write();
meanv2parentmvb_q2out->Write();
meanv2parentmvb_q2in->Write();
meanv2parentmvb_q2parent->Write();
meanv2mvb_q2parent->Write();

meanptparent_q2parent->Write();
meanpt_q2parent->Write();
meanptparent_q2->Write();
meanpt_q2->Write();
meanptmptb_q2parent->Write();
meanptmptb_q2->Write();

mult_etacut->Write();
numCMW_etacut->Write(); 
fracCMW_etacut->Write();

p_v2_rho2_Rx->Write();
p_v2_rho2_Rx_pbp->Write();

hMult->Write();
Hist_cos->Write();
Hist_cos_Ach->Write();
p_netChAsym_cos->Write();
p_cos_Q2->Write();
p_cos_EPD_Q2->Write();
p_cos_Q2_Ach1->Write();
p_cos_EPD_Q2_Ach1->Write();
p_cos_Q2_Ach2->Write();
p_cos_EPD_Q2_Ach2->Write();
p_cos_Q2_Ach3->Write();
p_cos_EPD_Q2_Ach3->Write();
p_cos_Q2_Ach4->Write();
p_cos_EPD_Q2_Ach4->Write();
p_cos_Q2_Ach5->Write();
p_cos_EPD_Q2_Ach5->Write();
p_cos_Q2_parent->Write();
p_cos_EPD_Q2_parent->Write();
p_cos_Q2_parent_Ach1->Write();
p_cos_EPD_Q2_parent_Ach1->Write();
p_cos_Q2_parent_Ach2->Write();
p_cos_EPD_Q2_parent_Ach2->Write();
p_cos_Q2_parent_Ach3->Write();
p_cos_EPD_Q2_parent_Ach3->Write();
p_cos_Q2_parent_Ach4->Write();
p_cos_EPD_Q2_parent_Ach4->Write();
p_cos_Q2_parent_Ach5->Write();
p_cos_EPD_Q2_parent_Ach5->Write();

p_parity->Write();
p_delta->Write();
p_parityb->Write();
p_deltab->Write();
p_v1v1->Write();
p_a1a1->Write();
p_parity_q2->Write();
p_delta_q2->Write();
p_v1v1_q2->Write();
p_a1a1_q2->Write();
p_parity_q2parent->Write();
p_delta_q2parent->Write();
p_v1v1_q2parent->Write();
p_a1a1_q2parent->Write();

Hist_TPC_EP_east->Write();
Hist_TPC_EP_west->Write();
Hist_EPD_EP_east->Write();
Hist_EPD_EP_west->Write();

Hist_Phi_TPC_east->Write();
Hist_Phi_TPC_west->Write();
Hist_Phi_EPD_east->Write();
Hist_Phi_EPD_west->Write();
p_phi_Q2_pbp->Write();
p_phi_EPD_west_Q2_pbp->Write();
p_phi_EPD_east_Q2_pbp->Write();
p_phi_TPC_west_Q2_pbp->Write();
p_phi_TPC_east_Q2_pbp->Write();

f->Close(); // End write into .root file

}

double RadSys(double rad, double phi, double Rx) {
  return sqrt(pow(rad*cos(phi)/Rx,2.)+pow(rad*sin(phi),2.));
}

double BosPhi(double phi, double Rx) {
  double phis = TMath::ATan(Rx*Rx*TMath::Tan(phi));
  if (phi>TMath::Pi()/2. && phi<TMath::Pi()*3./2.)     phis += TMath::Pi();
  else if (phi<2*TMath::Pi() && phi>TMath::Pi()*3./2.) phis += 2*TMath::Pi();
  return phis;
}
int ReadWeight(char* InFileName) {
    TFile *re_file = TFile::Open(InFileName);
    if(!re_file->IsOpen()) return 0;
    get_p_v2_eta_pt_pos_1 = (TProfile2D*)re_file->Get("p_v2_eta_pt_pos");
    get_p_v2_eta_pt_neg_1 = (TProfile2D*)re_file->Get("p_v2_eta_pt_neg");
    get_p_v2_eta_pt_pos_2 = (TProfile2D*)re_file->Get("p_v2_eta_pt_pos");
    get_p_v2_eta_pt_neg_2 = (TProfile2D*)re_file->Get("p_v2_eta_pt_neg");
    get_p_v2_eta_pt_pos_3 = (TProfile2D*)re_file->Get("p_v2_eta_pt_pos");
    get_p_v2_eta_pt_neg_3 = (TProfile2D*)re_file->Get("p_v2_eta_pt_neg");
    get_p_v2_eta_pt_pos_4 = (TProfile2D*)re_file->Get("p_v2_eta_pt_pos");
    get_p_v2_eta_pt_neg_4 = (TProfile2D*)re_file->Get("p_v2_eta_pt_neg");
    get_p_v2_eta_pt_pos_5 = (TProfile2D*)re_file->Get("p_v2_eta_pt_pos");
    get_p_v2_eta_pt_neg_5 = (TProfile2D*)re_file->Get("p_v2_eta_pt_neg");
    get_p_v2_pt_bothin    = (TProfile*)re_file->Get("p_v2_pt_both");
    get_p_v2_pt_onein     = (TProfile*)re_file->Get("p_v2_pt_one");
    get_h_pt_bothin       = (TH1D*)re_file->Get("h_pt_both");
    get_h_pt_onein        = (TH1D*)re_file->Get("h_pt_one");
	
	cout<<get_p_v2_pt_bothin->GetEntries()<<", "<<get_p_v2_pt_onein->GetEntries()<<endl;
	cout<<get_h_pt_bothin->GetEntries()<<", "<<get_h_pt_onein->GetEntries()<<endl;
    get_p_v2_eta_pos_1 = get_p_v2_eta_pt_pos_1->ProfileX("p1eta");
    get_p_v2_eta_pos_2 = get_p_v2_eta_pt_pos_2->ProfileX("p2eta");
    get_p_v2_eta_pos_3 = get_p_v2_eta_pt_pos_3->ProfileX("p3eta");
    get_p_v2_eta_pos_4 = get_p_v2_eta_pt_pos_4->ProfileX("p4eta");
    get_p_v2_eta_pos_5 = get_p_v2_eta_pt_pos_5->ProfileX("p5eta");
    get_p_v2_eta_neg_1 = get_p_v2_eta_pt_neg_1->ProfileX("n1eta");
    get_p_v2_eta_neg_2 = get_p_v2_eta_pt_neg_2->ProfileX("n2eta");
    get_p_v2_eta_neg_3 = get_p_v2_eta_pt_neg_3->ProfileX("n3eta");
    get_p_v2_eta_neg_4 = get_p_v2_eta_pt_neg_4->ProfileX("n4eta");
    get_p_v2_eta_neg_5 = get_p_v2_eta_pt_neg_5->ProfileX("n5eta");

    get_p_v2_pt_pos_1 = get_p_v2_eta_pt_pos_1->ProfileY("p1pt");
    get_p_v2_pt_pos_2 = get_p_v2_eta_pt_pos_2->ProfileY("p2pt");
    get_p_v2_pt_pos_3 = get_p_v2_eta_pt_pos_3->ProfileY("p3pt");
    get_p_v2_pt_pos_4 = get_p_v2_eta_pt_pos_4->ProfileY("p4pt");
    get_p_v2_pt_pos_5 = get_p_v2_eta_pt_pos_5->ProfileY("p5pt");
    get_p_v2_pt_neg_1 = get_p_v2_eta_pt_neg_1->ProfileY("n1pt");
    get_p_v2_pt_neg_2 = get_p_v2_eta_pt_neg_2->ProfileY("n2pt");
    get_p_v2_pt_neg_3 = get_p_v2_eta_pt_neg_3->ProfileY("n3pt");
    get_p_v2_pt_neg_4 = get_p_v2_eta_pt_neg_4->ProfileY("n4pt");
    get_p_v2_pt_neg_5 = get_p_v2_eta_pt_neg_5->ProfileY("n5pt");

    return 1;
}
///////////////////////////////////////////////////
