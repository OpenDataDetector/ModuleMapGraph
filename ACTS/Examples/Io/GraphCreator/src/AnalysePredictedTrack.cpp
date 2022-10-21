// This file is part of the Acts project.
//
// Copyright (C) 2017 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.


#include "ActsExamples/Io/GraphCreator/AnalysePredictedTrack.hpp"
#include "ActsExamples/EventData/GeometryContainers.hpp"
#include "ActsExamples/Io/Csv/CsvParticleReader_athenaDataCsv.hpp"
#include "ActsExamples/Io/Csv/CsvPredictedTrackReader.hpp"
#include "ActsExamples/Framework/WhiteBoard.hpp"
#include "ActsExamples/Utilities/Paths.hpp"
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include <TROOT.h>
#include "Acts/Utilities/Logger.hpp"

using namespace ActsExamples;


AnalysePredictedTrack::AnalysePredictedTrack(const AnalysePredictedTrack::Config& cfg, Acts::Logging::Level lvl)
: m_cfg(cfg),
m_logger(Acts::getDefaultLogger("AnalysePredictedTrack", lvl))

{

    //NOTHING

}

std::string AnalysePredictedTrack::name() const {  
    return "AnalysePredictedTrack";
}

ProcessCode AnalysePredictedTrack::write(const AlgorithmContext& ctx) {

    using ParticlesContainer = std::multimap<int long,ActsExamples::CsvParticleReader_athenaDataCsv::Particles>;
    const auto& inputParticles =ctx.eventStore.get<ParticlesContainer>("particles");

    using TrackContainer = std::vector<ActsExamples::CsvPredictedTrackReader::Track>;
    const auto& inputTrack=ctx.eventStore.get<TrackContainer>("predicted_track");

    
    //track = prediction
    //particle = particle

    std::vector<struct m_track_truthAssociation> tracks_library;
    std::vector<struct m_track_truthAssociation> missed_tracks_library;
    //the tracks libraries where the results will be store. Could be store into a root tree as well (it should be)

    //A) The first thing to do is to retrieve which was the particle the GNN reconstruct. To do so:
        // 1) Particle id associated with each hits are retrieve and listed (this is done in the reader !)
            //which give as an example => track of 5 hits => vector of vector of 5 particle ids related to each hits
            // a vector of vector is chosen because one hit can be associated with two particle ids (would be bad to miss a perfect because of it)
        //2) the particle id in majority is considered as the particle the GNN reconstruct. The pourcentage of appearance of this particle
        //is kept in memory as it is usefull for matching
            //for example a track of 10 hits with the main particle id having an appareance of 60% means that 6/10 hits belong to the same main particle

    for (auto& track : inputTrack){ 
        if (track.list_hits.size() <3 ) continue;
        m_track_truthAssociation track_truthAssociation;
        track_truthAssociation.list_hits_track = track.list_hits;
        //track_truthAssociation.list_pids_track = track.list_pids;
        getMainPid(track,track_truthAssociation); //function used to do A.2)
        tracks_library.push_back(track_truthAssociation); 
    }
    
    //B) The next thing to do is to loop over the particle and compute matching performances

    // sort the track library base on the particle id
    //if same particle id sort such that the longuest track appear first
    std::sort( tracks_library.begin( ), tracks_library.end( ),
        []( struct m_track_truthAssociation& a, struct m_track_truthAssociation& b ){
        if (a.main_pid == b.main_pid) return (a.list_hits_track.size() > b.list_hits_track.size());
        return (a.main_pid < b.main_pid);
    } );

    //loop over particles having at least three hits
    //
    for (auto& p : inputParticles){
        
        auto reconstructed_tracks = makeRange(std::equal_range(tracks_library.begin(), tracks_library.end(),
                                                p.first, CompareParticleId{}));
        if (reconstructed_tracks.size() == 0 ) {
            // the particle have no track associated with
            m_track_truthAssociation track_missed;
            std::vector<int> hvoid{-1};
            std::vector< int long > pvoid{-1};
            
            track_missed.vx_particleMatched          = p.second.vx;
            track_missed.vy_particleMatched          = p.second.vy;
            track_missed.vz_particleMatched          = p.second.vz;
            track_missed.pt_particleMatched          = p.second.pt;
            track_missed.eta_particleMatched         = p.second.eta;
            //track_missed.list_hits_particleMatched   = p.second.list_hits;
            track_missed.barcode_particleMatched     = p.second.barcode;
            track_missed.particle_id_particleMatched = p.second.particle_id;
            //track dummy values
            track_missed.track_number                = -1;
            track_missed.main_pid                    = -1; 
            track_missed.appearance_percent          = -1.; 
            track_missed.list_hits_track             = hvoid;
            track_missed.list_pids_track             = pvoid;
            track_missed.percent_hit_miss            = -1.;
            track_missed.is_perfectMatching          = false;
            track_missed.diff_len_track_particle     = 100.;

            track_missed.shared_hit                  = -1; 
            track_missed.shared                      = false;
            track_missed.split_cluster               = hvoid; 
            track_missed.choose_one_splitCluster     = -1;

            missed_tracks_library.push_back(track_missed); 
            continue;
        }
     
        //There can be multiple reconstruction for a single particle.
        //In that case, we considere only the longuest track using the fact that they are sorted by size
        //All tracks are kept in memory, the flag track_number count the number of track per particle
        //The track are sorted by size, so the track_number = 1 is the one considered for performance
        int track_number = 1;

        for (auto& track : reconstructed_tracks) {
            track.vx_particleMatched          = p.second.vx;
            track.vy_particleMatched          = p.second.vy;
            track.vz_particleMatched          = p.second.vz;
            track.pt_particleMatched          = p.second.pt;
            track.eta_particleMatched         = p.second.eta;
            track.barcode_particleMatched     = p.second.barcode;
            track.particle_id_particleMatched = p.second.particle_id;

            //Compute matching quality criteria
            track.diff_len_track_particle     = track.list_hits_track.size()- p.second.list_hits.size();
            //a positive diff_len_track_particle means that the track contain more hit than the particle
            //a neagative diff_len_track_particle means that the track contain less hit than the particle

            int n_common_hits = getNumberCommonHit(p.second.list_hits, track);
            track.percent_hit_miss            = float(p.second.list_hits.size() - n_common_hits) / p.second.list_hits.size();
            
            //perfect matching
            track.is_perfectMatching          = false;
            if (n_common_hits == track.list_hits_particleMatched.size() &&  track.percent_hit_miss ==0. && track.appearance_percent==100.) track.is_perfectMatching = true;
        
            track.track_number                = track_number++;

            /*
            if (!track.is_perfectMatching && p.second.pt>1 && p.second.barcode<200000){
                std::cout<<"\nParticle "<<p.second.particle_id<<std::endl;
                for (auto& hit : track.list_hits_particleMatched) std::cout<< hit << std::endl;
                std::cout<<"\nTrack "<<std::endl;
                for (auto& hit : track.list_hits_track) std::cout<< hit << std::endl;
            }
            */

            if (p.second.particle_id == 67860200303){
                for(auto& pid: track.list_pids_track) std::cout<<"pid "<<pid<<std::endl;
                for(auto& hit: track.list_hits_track) std::cout<<"hit "<<hit<<std::endl;
            }
        }
    }
    
    std::cout<<"There is "<<missed_tracks_library.size()<<" particles with no track, i.e "<<float(missed_tracks_library.size())/inputParticles.size()*100<<"% of particles having at least three hits." <<std::endl;
    std::cout<<tracks_library.size()<<std::endl;
    /*
    /////////////////////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////Write the two librairies into a single root file//////////////////////////////
    /////////////////////////////////////////////////////////////////////////////////////////////////////////


    std::string output_tree = "event" + std::to_string(ctx.eventNumber) + "_matchTrackParticle.root";
    auto out_path = joinPaths(m_cfg.outputDir, output_tree);
    TFile *RootFile = TFile::Open(out_path.c_str(), "RECREATE");
    TTree *track_librairies = new TTree("track_librairies","Tree containing all the reconstructed tracks of an event");
    gROOT->ProcessLine("#include <vector>");

    //Branch variables
    int long br_main_pid; 
    float br_appearance_percent; 
    std::vector<int> br_list_hits_track; 
    std::vector< long int > br_list_pids_track; 
    int br_track_number; 
    int long br_particle_id_particleMatched;
    float br_vx_particleMatched;
    float br_vy_particleMatched;
    float br_vz_particleMatched;
    float br_pt_particleMatched;
    float br_eta_particleMatched;
    std::vector<int> br_list_hits_particleMatched;
    int long br_barcode_particleMatched;
    float br_percent_hit_miss;
    bool br_is_perfectMatching;
    int br_diff_len_track_particle;

    int br_shared_hit; 
    bool br_shared;
    std::vector<int> br_split_cluster; 
    int br_choose_one_splitCluster; 

    
    //Branch
    track_librairies->Branch("main_pid",&br_main_pid,"main_pid/l");
    track_librairies->Branch("appearance_percent",&br_appearance_percent,"appearance_percent/F");
    track_librairies->Branch("list_hits_track",&br_list_hits_track);
    track_librairies->Branch("list_pids_track",&br_list_pids_track);
    track_librairies->Branch("track_number",&br_track_number,"track_number/i");
    track_librairies->Branch("particle_id_particleMatched",&br_particle_id_particleMatched,"particle_id_particleMatched/l");
    track_librairies->Branch("vx_particleMatched",&br_vx_particleMatched,"vx_particleMatched/F");
    track_librairies->Branch("vy_particleMatched",&br_vy_particleMatched,"vy_particleMatched/F");
    track_librairies->Branch("vz_particleMatched",&br_vz_particleMatched,"vz_particleMatched/F");
    track_librairies->Branch("pt_particleMatched",&br_pt_particleMatched,"pt_particleMatched/F");
    track_librairies->Branch("eta_particleMatched",&br_eta_particleMatched,"eta_particleMatched/F");
    track_librairies->Branch("list_hits_particleMatched",&br_list_hits_particleMatched);
    track_librairies->Branch("barcode_particleMatched",&br_barcode_particleMatched,"barcode_particleMatched/l");
    track_librairies->Branch("percent_hit_miss",&br_percent_hit_miss,"percent_hit_miss/F");
    track_librairies->Branch("is_perfectMatching",&br_is_perfectMatching,"is_perfectMatching/O");
    track_librairies->Branch("diff_len_track_particle",&br_diff_len_track_particle,"diff_len_track_particle/i");
    track_librairies->Branch("shared_hit",&br_shared_hit,"shared_hit/i");
    track_librairies->Branch("choose_one_splitCluster",&br_choose_one_splitCluster,"choose_one_splitCluster/i");
    track_librairies->Branch("shared",&br_shared,"shared/O");
    track_librairies->Branch("split_cluster",&br_split_cluster);

   
    //loop over the track_librairie
    for(auto& track: tracks_library){
        br_main_pid                               = track.main_pid;
        br_appearance_percent                     = track.appearance_percent;
        br_list_hits_track                        = track.list_hits_track; 
        br_list_pids_track                        = track.list_pids_track;
        br_track_number                           = track.track_number;
        br_particle_id_particleMatched            = track.particle_id_particleMatched;
        br_vx_particleMatched                     = track.vx_particleMatched;
        br_vy_particleMatched                     = track.vy_particleMatched;
        br_vz_particleMatched                     = track.vz_particleMatched;
        br_pt_particleMatched                     = track.pt_particleMatched;
        br_eta_particleMatched                    = track.eta_particleMatched;
        br_list_hits_particleMatched              = track.list_hits_particleMatched;
        br_barcode_particleMatched                = track.barcode_particleMatched;
        br_percent_hit_miss                       = track.percent_hit_miss;
        br_is_perfectMatching                     = track.is_perfectMatching;
        br_diff_len_track_particle                = track.diff_len_track_particle;
        br_shared_hit                             = track.shared_hit;
        br_choose_one_splitCluster                = track.choose_one_splitCluster;
        br_shared                                 = track.shared;
        br_split_cluster                          = track.split_cluster;
        
        track_librairies->Fill();

    }
    //also loop over the missed track_librairie
    for(auto& track: missed_tracks_library){

        br_main_pid                               = track.main_pid;
        br_appearance_percent                     = track.appearance_percent;
        br_list_hits_track                        = track.list_hits_track; 
        br_list_pids_track                        = track.list_pids_track;
        br_track_number                           = track.track_number;
        br_particle_id_particleMatched            = track.particle_id_particleMatched;
        br_vx_particleMatched                     = track.vx_particleMatched;
        br_vy_particleMatched                     = track.vy_particleMatched;
        br_vz_particleMatched                     = track.vz_particleMatched;
        br_pt_particleMatched                     = track.pt_particleMatched;
        br_eta_particleMatched                    = track.eta_particleMatched;
        br_list_hits_particleMatched              = track.list_hits_particleMatched;
        br_barcode_particleMatched                = track.barcode_particleMatched;
        br_percent_hit_miss                       = track.percent_hit_miss;
        br_is_perfectMatching                     = track.is_perfectMatching;
        br_diff_len_track_particle                = track.diff_len_track_particle;
        br_shared_hit                             = track.shared_hit;
        br_choose_one_splitCluster                = track.choose_one_splitCluster;
        br_shared                                 = track.shared;
        br_split_cluster                          = track.split_cluster;
        
        track_librairies->Fill();

    }
    
    
    
    //write the librairies for the event considered
    RootFile->cd();
    track_librairies->Write();
    RootFile->Close();
    */
    return ProcessCode::SUCCESS;
}


ProcessCode AnalysePredictedTrack::endRun() {

    return ProcessCode::SUCCESS;
}


/////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////USEFUL FUNCTIONS////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////////////////////


void AnalysePredictedTrack::getMainPid(const ActsExamples::CsvPredictedTrackReader::Track track, ActsExamples::AnalysePredictedTrack::m_track_truthAssociation& track_truthAssociation) const{
    /*
        Retrieve the main pids of a track.
        Also deals with shared hits
    */

    //This should be fill to have more information regarding shared hits 
    track_truthAssociation.shared_hit= -1; 
    std::vector<int> hvoid{-1};
    track_truthAssociation.split_cluster = hvoid; 
    //done
    track_truthAssociation.shared =false;

    std::vector<std::pair<int long, int>> vec_PIDcount;
    int count = 0;
    for(auto& ps : track.list_pids){
        // Remember than a hit could be associated with more than only one particle
        // In that case, the count is increase by one for each of this particle
        // i.e we "choose" the particle associated with the hits such that it stick with the main one
        for (auto& p: ps){
            //TO DO : a better implementation can be find
            bool found = false;
            for (auto& l: vec_PIDcount){
                if (l.first == p){
                    found = true;
                    l.second++;
                    break;
                }
            }
            if (!found){
                count=1;
                vec_PIDcount.push_back(std::pair<int long,int>(p,count));
            }
        }
    }
    
    //Sort the map so the first element is the one having the highest count
    std::sort( vec_PIDcount.begin( ), vec_PIDcount.end( ),
        []( std::pair<int long, int>& a, std::pair<int long, int>& b ){
        return (a.second > b.second);
    } );

    //TO DO: if equality happen, the main is randomly chose.

    //if there is any shared hits, then we give the hits the pid of the main particle 
    std::vector<int long> list_pids_vect;
    bool attached_pid = false;
    for (auto& pids : track.list_pids){
        if (pids.size() == 1){
            list_pids_vect.push_back(pids[0]); //"common" hit
        }else{ //shared hit
            track_truthAssociation.shared = true;
            for (auto& pid : pids){
                if (pid == vec_PIDcount[0].first){
                    attached_pid=true;
                    list_pids_vect.push_back(pid);
                    break;
                }
            }
            if (!attached_pid) list_pids_vect.push_back(pids[0]);
            //if the shared hit have pids != than the main found, we give it the first pid (randomly) but 
            //remember that there is a shared it with the boolean flag
        }

    }
        
    track_truthAssociation.main_pid = vec_PIDcount[0].first;
    track_truthAssociation.appearance_percent = float(vec_PIDcount[0].second)/track.list_hits.size() * 100;
    track_truthAssociation.list_pids_track = list_pids_vect;
}

int AnalysePredictedTrack::getNumberCommonHit(std::vector<std::vector<int>> hitsParticle, ActsExamples::AnalysePredictedTrack::m_track_truthAssociation& track_truthAssociation) {
    /*
    Compute the number of common hits between the particle and the track
    */


    std::sort( track_truthAssociation.list_hits_track.begin(),  track_truthAssociation.list_hits_track.end() );
    std::vector<int> L_hitTrack = track_truthAssociation.list_hits_track;

    /*
    std::cout<<"\ntrack"<<std::endl;
    for (auto& i : L_hitTrack) std::cout<<i<<std::endl;

    std::cout<<"\nparticle "<<hitsParticle.size()<<std::endl;
    for (auto& hits : hitsParticle) {
        std::cout<<"Size "<<hits.size()<<std::endl;
        for (auto& h: hits){
             std::cout<<h<<std::endl;
        }
    }
    */
    
    std::vector<int> L_hitParticle;
    //std::vector<int>::iterator it_split, st_split;
    //track_truthAssociation.split_cluster               //to fill
    //track_truthAssociation.choose_one_splitCluster     //to fill

    //if there is a split cluster, we "choose" the hits i.e we only considere one hit
    //To choose the hit: if there is one hit in common with the track we choose it
    // if not, we take the first one (remember they are sorted by distance with particle vertex)

    for (auto& hits : hitsParticle){
        if (hits.size()>1){
            //std::vector<int> split(hits.size() + L_hitTrack.size());
            bool found = false;
            for (auto& HitInTrack: L_hitTrack){
                for (auto& h: hits){
                    if (h == HitInTrack){
                        found = true;
                        L_hitParticle.push_back(h);
                        break;
                    }
                }
            }
            if (!found)  L_hitParticle.push_back(hits[0]);
        }else{
            L_hitParticle.push_back(hits[0]);
        }
    }
    //std::cout<<"\ncommon"<<std::endl;
    //for (auto& H: L_hitParticle) std::cout<<H<<std::endl;
    //write dummy line to get the L_hitParticle into just vector !

    std::sort(L_hitParticle.begin(), L_hitParticle.end() );
    
    std::vector<int> common(L_hitParticle.size() + L_hitTrack.size());
    std::vector<int>::iterator it;//, st;
    //finding the common elements
    it = set_intersection(L_hitParticle.begin(), L_hitParticle.end(), L_hitTrack.begin(), L_hitTrack.end(), common.begin());
   
    /*
    std::cout<<"\ntrack"<<std::endl;
    for (auto& i : L_hitTrack) std::cout<<i<<std::endl;
    std::cout<<"\nparticle"<<std::endl;
    for (auto& i : L_hitParticle) std::cout<<i<<std::endl;
    std::cout<<"\ncommon"<<std::endl;
    for (st = common.begin(); st != it; ++st) std::cout<<*st<<std::endl;
    */

    int n_common_hits = std::distance(common.begin(), it);
    track_truthAssociation.list_hits_particleMatched   = L_hitParticle;

    return n_common_hits;
}