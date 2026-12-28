// Run using:
//   build/reroot -l -q 'analysis/trigscint/scint_pe.C("o_trigscint_moller_lg350mm_10k_pe.root")'

void scint_pe(const TString& files)
{
  TChain* T = new TChain("T");
  T->Add(files);

  std::vector<remollEventParticle_t>* parts = 0;
  std::vector<remollGenericDetectorHit_t>* hits = 0;

  T->SetBranchAddress("hit", &hits);
  T->SetBranchAddress("part", &parts);

  TH1F primary_e("primary_e","Primary electrons hitting the Scintillator; Momentum (MeV)",500,500,9000);
  TH1F primary_e_vx("primary_e_vx","Primary electrons hitting the Scintillator; Vertex X (mm)",300,-150,150);
  TH1F primary_e_vy("primary_e_vy","Primary electrons hitting the Scintillator; Vertex Y (mm)",520,-260,260);

  TH1F hpe("hpe","Photo-electrons on PMT; PE count; Events",200,0,250);
  TH1F hpe_bottom("hpe_bottom","Photo-electrons from bottom region (-250 to -100 mm); PE count; Events",200,0,250);
  TH1F hpe_center("hpe_center","Photo-electrons from center region (-100 to 100 mm); PE count; Events",200,0,250);
  TH1F hpe_top("hpe_top","Photo-electrons from top region (100 to 250 mm); PE count; Events",200,0,250);

  TH1F hpe_t("hpe_t","Photon arrival times on PMT; drift time (ns); Photon counts",200,0,100);

  TH2F hpe_n("hpe_n","Events with PE versus impact position; X (mm); Y (mm)",20,-300,+300,20,-300,+300);
  TH2F hpe_xy("hpe_xy","Photo-electrons versus impact position; X (mm); Y (mm)",20,-300,+300,20,-300,+300);

  TH1F hpe_5ns("hpe_5ns", "PE counts within 5 ns; PE count; Events", 200, 0, 100);
  TH1F hpe_10ns("hpe_10ns", "PE counts within 10 ns; PE count; Events", 200, 0, 150);
  TH1F hpe_15ns("hpe_15ns", "PE counts within 15 ns; PE count; Events", 200, 0, 200);
  TH1F hpe_20ns("hpe_20ns", "PE counts within 20 ns; PE count; Events", 200, 0, 200);
  TH1F hpe_total("hpe_total", "Total PE counts within 100 ns; PE count; Events", 200, 0, 250);

  Int_t nevent = 0;
  Int_t nScintHits = 0;
  Int_t nEventsWithPE = 0;

  for (size_t iev = 0; iev < T->GetEntries(); iev++) {
    T->GetEntry(iev);
    nevent++;

    Int_t npe_5ns  = 0;
    Int_t npe_10ns = 0;
    Int_t npe_15ns = 0;
    Int_t npe_20ns = 0;
    Int_t npe_all  = 0;

    Int_t npe = 0;
    Double_t vx = 0, vy = 0, p = 0;

    Bool_t kScintHit = kFALSE;

    // First check whether the primary electron hit the scintillator sensitive detector
    for (size_t ihit = 0; ihit < hits->size(); ihit++) {
      remollGenericDetectorHit_t hit = hits->at(ihit);

      if (hit.det == 10000 && hit.pid == 11 && hit.trid == 1) {
        kScintHit = kTRUE;
        nScintHits++;
        break;
      }
    }

    // Only count PMT PE for events that hit the scintillator
    if (kScintHit) {
      for (size_t ihit = 0; ihit < hits->size(); ihit++) {
        remollGenericDetectorHit_t hit = hits->at(ihit);

        if (hit.det == 10 && hit.pid == 0) {
          if (hit.t >= 0 && hit.t < 100) {
            npe++;
            npe_all++;

            if (hit.t <= 5)  npe_5ns++;
            if (hit.t <= 10) npe_10ns++;
            if (hit.t <= 15) npe_15ns++;
            if (hit.t <= 20) npe_20ns++;

            hpe_t.Fill(hit.t);
          }
        }
      }

      if (npe_all > 0) {
        nEventsWithPE++;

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
        p  = part.p;
      }

      if (npe > 0) {
        primary_e.Fill(p);
        primary_e_vx.Fill(vx);
        primary_e_vy.Fill(vy);

        hpe.Fill(npe);
        hpe_n.Fill(vx,vy);
        hpe_xy.Fill(vx,vy,npe);

        if (vy < -100 && vy >= -300) {
          hpe_bottom.Fill(npe);
        } else if (vy < 100 && vy >= -100) {
          hpe_center.Fill(npe);
        } else if (vy < 300 && vy >= 100) {
          hpe_top.Fill(npe);
        }
      }
    }
  }

  std::cout << "Total events " << nevent << std::endl;
  std::cout << "Hits on the Scint " << nScintHits << std::endl;
  std::cout << "Events with PE>0 " << nEventsWithPE << std::endl;
  std::cout << "Events with PE=0 " << (nScintHits - nEventsWithPE) << std::endl;

  std::cout << "Efficiency (PE>0 relative to scint hits) "
            << 100.0*nEventsWithPE/nScintHits << std::endl;

  std::cout << "Efficiency (PE>0 relative to total events) "
            << 100.0*nEventsWithPE/nevent << std::endl;

  std::cout << "AVG PE Whole Scint (PE>0) "
            << hpe.GetMean() << " " << hpe.GetMeanError()
            << " Events " << hpe.GetEntries() << std::endl;

  std::cout << "AVG PE Bottom Scint "
            << hpe_bottom.GetMean() << " " << hpe_bottom.GetMeanError() << std::endl;

  std::cout << "AVG PE Center Scint "
            << hpe_center.GetMean() << " " << hpe_center.GetMeanError() << std::endl;

  std::cout << "AVG PE Top Scint "
            << hpe_top.GetMean() << " " << hpe_top.GetMeanError() << std::endl;

  TCanvas c;

  hpe_5ns.Draw();
  c.SaveAs("./Simulation_Plots/TrigScint_lg/Timing_Window/pe_distribution_5ns.png");

  hpe_10ns.Draw();
  c.SaveAs("./Simulation_Plots/TrigScint_lg/Timing_Window/pe_distribution_10ns.png");

  hpe_15ns.Draw();
  c.SaveAs("./Simulation_Plots/TrigScint_lg/Timing_Window/pe_distribution_15ns.png");

  hpe_20ns.Draw();
  c.SaveAs("./Simulation_Plots/TrigScint_lg/Timing_Window/pe_distribution_20ns.png");

  hpe_total.Draw();
  c.SaveAs("./Simulation_Plots/TrigScint_lg/Timing_Window/pe_distribution_total.png");

  hpe.Draw();
  c.SaveAs("./Simulation_Plots/TrigScint_lg/Timing_Window/pe_distribution_total_event_PE.png");

  hpe_t.Draw();
  c.SaveAs("./Simulation_Plots/TrigScint_lg/Timing_Window/pe_arrival_time_all_events.png");
}
