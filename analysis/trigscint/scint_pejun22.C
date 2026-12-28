
// Run using (for example):
//   build/reroot -l -q 'analysis/trigscint/scint_pe.C("o_trigscint_moller_248events_10k.root")'

void scint_pejun22(const TString& files)
{
  Double_t PE_Threshold=3.0;
  TChain* T = new TChain("T");
  T->Add(files);

  std::vector<remollEventParticle_t>* parts = 0;
  std::vector<remollGenericDetectorHit_t>* hits = 0;

  T->SetBranchAddress("hit", &hits);
  T->SetBranchAddress("part", &parts);

  TH1F hpe("hpe","Photo-electrons on scintillator detector photo-cathode",500,0,1000);
  TH1F hpe_t("hpe_t","Photo-electron arrival times on scintillator detector photo-cathode",200,0,200);
  TH2F hpe_n("hpe_n","Number of events versus impact position on scintillator",20,-200,+200,20,-300,+300);
  TH2F hpe_xy("hpe_xy","Photo-electrons versus impact position on scintillator",20,-200,+200,20,-300,+300);

  TH1F hpe_bottom("hpe_bottom","Photo-electrons on scintillator detector photo-cathode from bottom (-250 to -100 mm)",600,0,500);
  TH1F hpe_center("hpe_center","Photo-electrons on scintillator detector photo-cathode from center (-100 to 100 mm)",600,0,500);
  TH1F hpe_top("hpe_top","Photo-electrons on scintillator detector photo-cathode from top (100 to 250 mm)",600,0,500);
 
 
  TH1F hpe_thresh("hpe_thresh",Form("Photo-electrons above threshold %2.0f PE on scintillator detector photo-cathode",PE_Threshold),500,0,1000);
  TH2F hpe_below_thresh_n("hpe_below_thresh_n","Number of events below threshold (3.0 PE) impact position on scintillator",50,-300,+300,50,-300,+300);
  TH2F hpe_above_thresh_n("hpe_above_thresh_n","Number of events versus impact position on scintillator",40,-300,+300,40,-300,+300);
  TH1F hpe_t_thresh("hpe_t_thresh",Form("Arrival times of photo-electrons above threshold on photo-cathode (PE-%f); drift time (ns)",PE_Threshold),200,0,110);
  TH2F hpe_all_n("hpe_all_n","Number of events versus impact position on scintillator",50,-300,+300,50,-300,+300);
  
  
  TH1F hpe_5ns("hpe_5ns", "PE counts within 5 ns; PE count; Events", 500, 0, 500);
  TH1F hpe_10ns("hpe_10ns", "PE counts within 10 ns; PE count; Events", 500, 0, 500);
  TH1F hpe_15ns("hpe_15ns", "PE counts within 15 ns; PE count; Events", 500, 0, 500);
  TH1F hpe_20ns("hpe_20ns", "PE counts within 20 ns; PE count; Events", 500, 0, 500);
  TH1F hpe_total("hpe_total", "Total PE counts; PE count; Events", 500, 0, 1000);

  TH1F primary_e("primary_e","Primary electrons hitting the Scintillator; Momemtum (MeV)",500,0,9000);
  TH1F primary_e_vx("primary_e_vx","Primary electrons hitting the Scintillator;Vertex X (mm)",300,-150,150);
  TH1F primary_e_vy("primary_e_vy","Primary electrons hitting the Scintillator;Vertex Y (mm)",520,-260,260);
  TH1F primary_e_vx_zero_PE("primary_e_vx_zero_PE","Primary electrons hitting the Scintillator for Zero PE;Vertex X (mm)",300,-300,300);
  TH1F primary_e_vy_zero_PE("primary_e_vy_zero_PE","Primary electrons hitting the Scintillator for Zero PE;Vertex Y (mm)",300,-300,300);

  TH2F hpe_zero_n("hpe_zero_n","Event impact position on scintillator for PE=0",50,-300,+300,50,-300,+300);

  
  // Loop over events

  Int_t nevents = 0;
  Int_t nScintHits = 0;
  Int_t nEventsWithPE = 0; 
 
 for (size_t iev = 0; iev < T->GetEntries(); iev++) {
    T->GetEntry(iev);

    Int_t nlu = 0;
    Int_t npe = 0;
    Double_t vx, vy, p;
    nevents++;

    Bool_t kScintHit = kFALSE;

  //below are the list of the counters across the defined time windows
   Int_t npe_5ns  = 0;
   Int_t npe_10ns = 0;
   Int_t npe_15ns = 0;
   Int_t npe_20ns = 0;
   Int_t npe_all  = 0;


    for (size_t ihit = 0; ihit < hits->size(); ihit++) {
      remollGenericDetectorHit_t hit = hits->at(ihit);

        if (hit.det == 10000 && hit.pid == 11 && hit.trid == 1) {
        kScintHit = kTRUE;
        nScintHits++;
        break;
     	 }
       }
 
       
      if (kScintHit) {
          for (size_t ihit = 0; ihit < hits->size(); ihit++) {
          remollGenericDetectorHit_t hit = hits->at(ihit);

     	 // Count PE hits on photocathode
      	  if ((hit.det == 10 || hit.det == 11) && hit.pid == 0) {
       		if (hit.t >= 0 && hit.t < 100) {
			npe++;
                        npe_all++;
			
	    // for each PE hit, do the following:
             if (hit.t <= 5)  npe_5ns++;
             if (hit.t <= 10) npe_10ns++;
             if (hit.t <= 15) npe_15ns++;
             if (hit.t <= 20) npe_20ns++;


		hpe_t.Fill(hit.t);

	         if (npe>=PE_Threshold){
              hpe_t_thresh.Fill(hit.t); }

         		} 
      		 }
	}
 
    //note that kscinthit is yet to be closed with }
       
     if (npe_all > 0) {
                  hpe_5ns.Fill(npe_5ns);
                  hpe_10ns.Fill(npe_10ns);
                  hpe_15ns.Fill(npe_15ns);
                  hpe_20ns.Fill(npe_20ns);
                  hpe_total.Fill(npe_all);
               }


    for (size_t ipart = 0; ipart < parts->size(); ipart++) {
      remollEventParticle_t part = parts->at(ipart);

      vx = part.vx;
      vy = part.vy;
      p = part.p;
    }
  
      //fill all hits
    hpe_all_n.Fill(vx,vy);
     
  //note that	kscinthit is still yet to be closed with }

     if (npe){
        nEventsWithPE++;
       
        primary_e.Fill(p);
        primary_e_vx.Fill(vx);
        primary_e_vy.Fill(vy);
	hpe.Fill(npe);
	hpe_n.Fill(vx,vy);
    	hpe_xy.Fill(vx,vy,npe);

        if (npe>PE_Threshold){
          hpe_thresh.Fill(npe);
          hpe_above_thresh_n.Fill(vx,vy);//fill only for above threshold
           }
       
       if (vy<-100 && vy>=-300){
          hpe_bottom.Fill(npe);
        }
       else if (vy<100 && vy>=-100){
          hpe_center.Fill(npe);
        }
      else if (vy<300 && vy>=100){
          hpe_top.Fill(npe);
        }
    }  //this closing bracket closes if(npe)

  else {
	hpe_zero_n.Fill(vx,vy);
        primary_e_vx_zero_PE.Fill(vx);
        primary_e_vy_zero_PE.Fill(vy);
      }
     
    if (npe<PE_Threshold){
        hpe_below_thresh_n.Fill(vx,vy);
      }
    
    } // this closes the kscinthit function opened much earlier on 

   //kScintHit=kFALSE;

 }


  std::cout << "Total events" << " " << nevents << std::endl;
  std::cout << "Hits on the Scint " << nScintHits << std::endl;
  std::cout << "Mean PE count of PE events " << hpe.GetMean() << " " << "Count error "<< hpe.GetMeanError() << std::endl;
  std::cout << "Events with PE>0 " << nEventsWithPE << std::endl;
  std::cout << "Events with PE=0 "<< (nScintHits - hpe.GetEntries()) << std::endl;
  std::cout << "Events with PE>3 "<< hpe_thresh.GetEntries() << std::endl;
  std::cout << "Mean PE count of threholded events " << hpe_thresh.GetMean() << " " << "count error " << hpe_thresh.GetMeanError() << std::endl;
  std::cout <<" Thresholded Efficiency (PE>3) " << hpe_thresh.GetEntries()*100/nScintHits << " Total Effciency (PE>0) " << hpe.GetEntries()*100/nScintHits << std::endl;



  TCanvas c;

  //Time Windows Plots 


hpe_5ns.Draw();
c.SaveAs("./analysis/trigscint/summer26/analplots/2lg/TimingWindows/pe_distribution_5ns.png");

hpe_10ns.Draw();
c.SaveAs("./analysis/trigscint/summer26/analplots/2lg/TimingWindows/pe_distribution_10ns.png");

hpe_15ns.Draw();
c.SaveAs("./analysis/trigscint/summer26/analplots/2lg/TimingWindows/pe_distribution_15ns.png");

hpe_20ns.Draw();
c.SaveAs("./analysis/trigscint/summer26/analplots/2lg/TimingWindows/pe_distribution_20ns.png");

hpe_total.Draw();
c.SaveAs("./analysis/trigscint/summer26/analplots/2lg/TimingWindows/pe_distribution_total.png");
  

/*
  hpe.Draw();
  c.SaveAs("shortlg_scint_pe_Allenabledmarapr5_dia10.png");
  hpe_t.Draw();
  c.SaveAs("shortlg_scint_pe_t_Allenabledapr5_A_dia10.png");
  hpe_n.Draw("colz");
  c.SaveAs("shortlg_scint_pe_n_Allenabledapr5_dia10.png");	
  hpe_xy.Draw("colz");
  c.SaveAs("shortlg_scint_pe_xy_Allenabledapr5_WAdia10.png");
*/

}
