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
#include "TRandom3.h"
#include "TMath.h"
#include "TGraphErrors.h"
#include "THnSparse.h"
#include "TLorentzVector.h"

double RadSys(double rads=0,double phis=0,double Rx=0);
double BosPhi(double phis=0,double Rx=0);
bool calcTypBF= false; //false;
bool calcTypCME=false;
bool calcTypCMW=false;
bool calcOnline=false;
const Double_t CenBins[11] = {0.,5.,10.,20.,30.,40.,50.,60.,70.,80.,90.};

void BW_generator(int nEvt=100, Long64_t seed=1)
{
cout<<"1st"<<endl; 
  //---------------------------
  // Paras preparation
  //---------------------------
  const double fMass = 0.1395; // Pion+/-
  double fracLCC[8] = {0.706,0.624,0.58,0.56, 0.54, 0.48, 0.47,0.464}; // LCC fraction for only use LCC to explain Exp data.
  // double fracLCC[8] = {0.600,0.594,0.54,0.52, 0.49, 0.46, 0.45,0.444}; // LCC fraction for explainning exp data together with CMW/CME signal.
  TRandom3 *gRandom = new TRandom3(0);
  gRandom->SetSeed(gRandom->Rndm()*100);
  
  // BW para.
  double rho0Val[9] = {1.26163, 1.2666, 1.25422, 1.22602, 1.19576, 1.14848, 1.08652,0.9936,0.90};
  double rho0Err[9] = {0.010439,0.01011,0.01396,0.01366,0.01115,0.01017,0.009513,0.0114,0.0};
  // double rho2Val[9] = {0.0201526, 0.0319807, 0.0449495, 0.0588247, 0.068093, 0.0698467, 0.0651333,0.0561,0.0}; 
  // Lower rhon2 (old) --> cannot fit v2(Exp) exactly. But we still use the lower rhon2 with adding the CME/CMW signal.
  double rho2Val[9] = {0.0538, 0.063, 0.11, 0.135, 0.15, 0.145, 0.121,0.115,0.0}; // Higher rhon2 to reach up to the v2 in Exp
  double rho2Err[9] = {0.00087638,0.0014616,0.00294638,0.00364378,0.0032272, 0.0027959,0.00233696,0.00245, 0.0};
  double rho4Val[9] = {0.0220175, 0.0203032, 0.0187454, 0.0193533, 0.0200887, 0.0201813, 0.0195, 0.0195, 0.0};
  double rho4Err[9] = {0.0015084,0.00169984,0.00231554,0.00274814,0.00302617,0.00404366, 0.00404,0.004, 0.0};
  double RxVal[9]   = {9.56096, 9.33685, 9.05065, 8.72321, 8.44751, 8.2290, 8.07123, 7.862, 7.000}; // Ry=10.0fm fixed (default value) BW fit.
  double RxErr[9]   = {0.01183, 0.01850, 0.03768, 0.04764, 0.04423, 0.0429, 0.04033, 0.0616, 0.000};
  //rho3 set by hand because BW does not fit v3 simulataneously:
  Double_t rho3Val[9] = {0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05}; // Used same value for all cent. 
  Double_t rho3Err = 0.002; 

  // Multiplicity determination
  Double_t KinCutRatio[9] = {0.43507719, 0.43209614, 0.431945, 0.428783, 0.4336, 0.428906, 0.427373, 0.423507, 0.423523}; // Ratio = multi(after pt,eta cut) / multi(before pt,eta cut)
  Double_t mu5TeV[9] = {2205+74, 1791+61, 1290+50, 851+50, 583.3+20, 359.5+10, 222.9, 106.4+10, 49.07}; // Read raw multiplicity value from ALICE; Also supported by PRL 106, 032301 (2011) 
  // Double_t mu5TeV[9] = {2125, 1780, 1290, 841, 563.3, 350.5, 211, 96.4, 49.07}; // Tuned multiplicity for add CMW/CME signal
  Double_t gMultPre[9];
  for (int i=0; i<9; ++i) gMultPre[i] = mu5TeV[i] / KinCutRatio[i];   
cout<<"2nd"<<endl;
  // NBD distribution of multiplicity
  Double_t NBDLow[9] = {1600, 1300, 900, 500, 400, 300, 0, 0, 0};
  Double_t NBDHigh[9] = {5000, 5000, 3000, 2000, 1200, 1000, 800, 0, 0}; // Low/High cut should be appropriate
  Double_t NStdDev[9] = {300, 300, 180, 124, 87, 63, 47, 28, 17}; // Read roughly from ALICE Pb-Pb 5TeV
  TF1* fNBD[9];
cout<<"3rd"<<endl;

  for(int j=0; j<9; j++) {
//      if(j==9) break;
      double N_Mean  = gMultPre[j]/(1.0+fracLCC[j]); //  Keep multiplicity to be around mu5TeV[i] in different fLCC
      double N_Sigma = TMath::Power(NStdDev[j], 2);
      double pNBD = N_Mean / N_Sigma;
      double rNBD = TMath::Power(N_Mean,2) / (N_Sigma - N_Mean);
cout<<"3rd "<<j<<endl;
      fNBD[j] = new TF1(Form("NBD%i", j),"TMath::Binomial([0]+x-1, x)*TMath::Power(1-[1], x)*TMath::Power([1], [0])", NBDLow[j], NBDHigh[j]);
      fNBD[j]->SetParameter(0, rNBD);
      fNBD[j]->SetParameter(1, pNBD);
  }

cout<<"4th"<<endl;
  // Boltz distribution for thermal
  TF1 *fBoltz1[9];
  double TempVal[9] = {91.3442,86.9569,84.7781,87.3677,91.6305,95.1377,98.1375,108.2,110}; // MeV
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
  TH1D     *fLccCheck = new TH1D("fLccCheck","fLccCheck", 57,0, 1);
  TH1D* hAch = new TH1D("ach","",200,-1,1);
  TH1D* hPt    = new TH1D("pt","",100,0,7);
  TH1D* hEta  = new TH1D("eta","",100,-7,7);
  TH1D* hPhi  = new TH1D("phi","",100,-7,7);

  //-----------------------------------
  // Physics v2, pT spectrum 
  //-----------------------------------

  TProfile*  hV2IntPro = new TProfile("V2IntPro","V2IntPro",10,CenBins,"s"); hV2IntPro->Sumw2();
  TProfile* pAch_nSwitchCMW = new TProfile("ach_nSwitchCMW","",91,-1,1); // Switch time depends on Ach  

  //----------------------------------
  // Physics Balance function
  //----------------------------------
  double EtaMax =0.8;
  double dEtaMin[4] = {0,0,0,0};
  double dEtaMax[4] = {2*EtaMax, 2*EtaMax, 2*EtaMax, 2*EtaMax};
  int Nbins[4] = {31,31,31,31};

  //----------------
  // Loop Evt
  //----------------
  const int NTRKMAX = 5000;
  double TotEvtMQP[3] ={0};
  double TotEvtMQN[3] ={0};

  double     fPtMin = 0.2;
  double     fPtMax = 5.0;
  int            fNbinsPt =  50;
  double     fPtWd =  (double)(fPtMax - fPtMin)/fNbinsPt;

  // Start loop event
  for (int iEvt = 0; iEvt < nEvt; ++iEvt) {
    if (iEvt%10000==0) cout<<"#loop event "<<iEvt<<endl;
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
    double rho0 = rho0Val[centBin];
    double rho2 = rho2Val[centBin];
    double rho3 = rho3Val[centBin];
    double rho4 = rho4Val[centBin];

    int        nPos=0, nNeg=0, nTrk=0, nPosLowPt=0, nNegLowPt=0;
    double sumCos2phi[6]={0}, sumCosphi[6]={0}, sumSinphi[6]={0}, sumCos2phiLowPt[6]={0};
    double pt[NTRKMAX]={0}, phi[NTRKMAX]={0}, x[NTRKMAX]={0}, y[NTRKMAX]={0}, eta[NTRKMAX]={0};
    int        charge[NTRKMAX]={0}, isTrkLCC[NTRKMAX]={0};

    Int_t nSourceNum = (Int_t)fNBD[centBin]->GetRandom();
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
      TLorentzVector bvec;
      bvec.SetPxPyPzE(sinh(rhob)*cos(phib),sinh(rhob)*sin(phib),cosh(rhob)*sinh(etas),cosh(rhob)*cosh(etas));
      TVector3 lp1b;
      lp1b = bvec.BoostVector();

      int nParticleThisPoint = -1;
      double fBkgforLCC = fracLCC[centBin];
      do {
        if (gRandom->Rndm() < fBkgforLCC) nParticleThisPoint=2;
        else nParticleThisPoint=1;  
      }while(nParticleThisPoint<0);

      // loop track at each point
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

        int chargeThisTrk=0;
        if (nParticleThisPoint==2 && iParticle==0) chargeThisTrk=1; 
        else if (nParticleThisPoint==2 && iParticle==1) chargeThisTrk=-1;
        else if (nParticleThisPoint==1) chargeThisTrk = (gRandom->Rndm()>0.5) ? 1 : -1; 
        if (chargeThisTrk==0) continue;
        
        if (ptThisTrk<fPtMin || ptThisTrk>fPtMax) continue;
        if (fabs(etaThisTrk)>0.8) continue;

        hPt  ->Fill(ptThisTrk);
        hEta->Fill(etaThisTrk);
        hPhi->Fill(phiThisTrk);
        hV2IntPro->Fill(centrality, cos(2*phiThisTrk));

        if (chargeThisTrk>0) {
          nPos++;
          sumCos2phi[0]+=cos(2*phiThisTrk);
          sumCosphi[0]+=cos(phiThisTrk);
          sumSinphi[0]+=sin(phiThisTrk);
        } else {
          nNeg++;
          sumCos2phi[1]+=cos(2*phiThisTrk);
          sumCosphi[1]+=cos(phiThisTrk);
          sumSinphi[1]+=sin(phiThisTrk);
        }

        if (ptThisTrk<2.0){ // Pt cut for CMW ---> Same with ALICE 5 TeV results 
              if (chargeThisTrk>0) {
                nPosLowPt++;
                sumCos2phiLowPt[0]+=cos(2*phiThisTrk);
              } else {
                nNegLowPt++;
                sumCos2phiLowPt[1]+=cos(2*phiThisTrk);
              }          
        }

        pt[nTrk]   = ptThisTrk; 
        phi[nTrk] = phiThisTrk;
        eta[nTrk] = etaThisTrk;
        charge[nTrk] = chargeThisTrk;
        x[nTrk] = xThisPoint;
        y[nTrk] = yThisPoint;
        if (nParticleThisPoint==2) isTrkLCC[nTrk] = 1;
        nTrk++;
      } // Track
    } // Spatial point

    double totNum = nSourceNum*fracLCC[centBin]*2+nSourceNum*(1-fracLCC[centBin]);
    // cout<<totNum<<"   "<<nTrk<<"  ratio : "<<nTrk/totNum<<endl;
    fLccCheck->Fill(nTrk/totNum);

    double ach = -999.;
    ach = (double)(nPosLowPt-nNegLowPt)/(nPosLowPt+nNegLowPt);
    hAch->Fill(ach);

  } // evt


  TFile* f = new TFile("out_comp_Cent0_BF.root", "RECREATE");
  f->cd();
    hXYEmisPoint->Scale(1./nEvt);
    hXYEmisPoint->Write();
    hAch->Write();
    hPt ->Write();
    hEta->Write();
    hPhi->Write();
    hV2IntPro->Write();
  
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

