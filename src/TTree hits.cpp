/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef TRACKING_SRC_TTREE_HITS_CPP_
#define TRACKING_SRC_TTREE_HITS_CPP_

#include "TTree hits.hpp"


//------------------------------------
template <class T>
void TTree_hits<T>::allocate_memory ()
//------------------------------------
{
    _hit_id = new std::vector<uint64_t>;
    _x = new std::vector<T>;
    _y = new std::vector<T>;
    _z = new std::vector<T>;
    _particle_ID = new std::vector <uint64_t>;
    _module_ID = new std::vector <uint64_t>;
    _hardware = new std::vector<std::string>;
    _barrel_endcap = new std::vector<int>;
    _particle_ID1 = new std::vector<uint64_t>;
    _particle_ID2 = new std:: vector<uint64_t>;
//    pt_particle = new vector<T>;
//    _eta_particle = new std::vector<T>;
//    vx_particle = new vector<T>;
//    vy_particle = new vector<T>;
//    athena_moduleId = new vector<long int>;
//    index = new vector<int>;
//    barcode = new vector<long int>;
//    subevent = new vector<int>;
//    _particle_pdgId = new std::vector<int>;
  _size = 0;
  _position = -1;
}


//--------------------------------------
template <class T>
void TTree_hits<T>::create_sorted_map ()
//--------------------------------------
{ assert (_size);

/*
  std::cout << "sub\n";
//  for (std::_Rb_tree_iterator<std::pair<const uint64_t, int>> TThits_ptr = _particleID_TTreeHits_map.begin(); TThits_ptr != _particleID_TTreeHits_map.end(); TThits_ptr++)
  for (std::_Rb_tree_iterator<std::pair<const uint64_t, int>> ptr = _particleID_TThits_map.begin(); ptr != _particleID_TTreeHits_map.end(); ptr++)
    { uint64_t particleID = ptr->first;
      std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, std::_Rb_tree_iterator<std::pair<const uint64_t, int>>> HitRange = _particleID_TTreeHits_map.equal_range (particleID);
      assert (v_hits.first != v_hits.second);
      for ()
//      int v_hits_size = std::distance (v_hits.first, v_hits.second);

///      std::multimap <std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, int> v_hits_map;
      std::_Rb_tree_iterator<std::pair<const uint64_t, uint64_t>> v_hits_ptr = v_hits.first;
//      for (int i=0; i<v_hits_size; i++)
//        v_hits_map.insert (std::pair <std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, int> (v_hits_ptr, v_hits_ptr->second);

//      if (v_hits_size > 1)
//        { std::vector<size_t> m_iterator_to_delete;
//          std::_Rb_tree_iterator<std::pair<const uint64_t, uint64_t>> v_hits_ptr = v_hits.first;


//        std::sort (v_hits.first, v_hits.second, [] (std::multimap<uint64_t, uint64_t>& map1, std::multimap<uint64_t, uint64_t>& map2 ){
//        return (std::sqrt(a.x_v*a.x_v+a.y_v*a.y_v+a.z_v*a.z_v) < std::sqrt(b.x_v*b.x_v+b.y_v*b.y_v+b.z_v*b.z_v));
//        } );


          
//        for (size_t i=0; i<v_hits_size-1; i++)
//          { std::_Rb_tree_iterator<std::pair<const uint64_t, int>> v_hits_nextptr = v_hits.first;
//            v_hits_nextptr++;
//              if ((*this)[v_hits_ptr->second].module_ID() == (*v_hits_nextptr->second).moduleID()) && i< v_hits.size() -1){
//                if (std::sqrt(v_hits[i].x_v*v_hits[i].x_v+v_hits[i].y_v*v_hits[i].y_v+v_hits[i].z_v*v_hits[i].z_v) > std::sqrt(v_hits[i+1].x_v*v_hits[i+1].x_v+v_hits[i+1].y_v*v_hits[i+1].y_v+v_hits[i+1].z_v*v_hits[i+1].z_v)){
//                    m_iterator_to_delete.push_back(i+1);
//                }else{
//                    m_iterator_to_delete.push_back(i);
//                }
//            }
//        }

particleID == (*_particle_ID)[0];
auto vn_hits = _particleID_TTreeHits_map.equal_range(particleID);
auto hits2=vn_hits.first;
      if (particleID == (*_particle_ID)[0])
        {      // std::cout << (*_particle_ID)[0] << " / " << particleID << std::endl; exit(0);
          for (auto hits = v_hits.first; hits != v_hits.second; hits++)
            { //get(hits->second);
              std::cout << "table : " << hits->first << " / " << hits->second << " / " << _moduleID_TTreeHits_map.find(hits->second)->second << " / " << hits2->first << " / " << hits2->second << std::endl;
              hits2++;
            }
          exit(0);
        }
    }
    */
}


//--------------------------
template <class T>
TTree_hits<T>::TTree_hits ()
//--------------------------
{
  allocate_memory();
}


//--------------------------------------------------
template <class T>
TTree_hits<T>::TTree_hits (const TTree_hits<T>& TTh)
//--------------------------------------------------
{
  _size = 0;
  *this = TTh;
}


/*
//--------------------------------------
template <class T>
TTree_hits<T>::TTree_hits (hits<T>& hts)
//--------------------------------------
{
  allocate_memory();
  for (std::_Rb_tree_iterator <std::pair <const uint64_t, hit<T> > > it=hts.begin(); it!=hts.end(); ++it)
    push_back (it->second);
      // converts multinap of hits into standard type
}
*/

//---------------------------
template <class T>
TTree_hits<T>::~TTree_hits ()
//---------------------------
{
    _size = 0;
    _position = -1;
    delete _hit_id;
    delete _x;
    delete _y;
    delete _z;
    delete _particle_ID;
    delete _module_ID;
    delete _hardware;
    delete _barrel_endcap;
    delete _particle_ID1;
    delete _particle_ID2;
//    delete pt_particle;
//    delete _eta_particle;
//    delete vx_particle;
//    delete vy_particle;
//    delete athena_moduleId;
//    delete index;
//    delete barcode;
//    delete subevent;
//    delete _particle_pdgId;
}


//-----------------------------------------------------------------
template <class T>
TTree_hits<T>& TTree_hits<T>::operator = (const TTree_hits<T>& TTh)
//-----------------------------------------------------------------
{
  assert (!_size || _size == TTh._size);
  assert (TTh._size);

  if (!_size) allocate_memory();
  _size = TTh._size;
  _position = TTh._position;

  for (int i=0; i<_size; i++)
    { (*_hit_id).push_back ((*TTh._hit_id)[i]);
      (*_x).push_back ((*TTh._x)[i]);
      (*_y).push_back ((*TTh._y)[i]);
      (*_z).push_back ((*TTh._z)[i]);
      (*_particle_ID).push_back ((*TTh._particle_ID)[i]);
      (*_module_ID).push_back ((*TTh._module_ID)[i]);
      (*_hardware).push_back ((*TTh._hardware)[i]);
      (*_barrel_endcap).push_back ((*TTh._barrel_endcap)[i]);
      (*_particle_ID1).push_back ((*TTh._particle_ID1)[i]);
      (*_particle_ID2).push_back ((*TTh._particle_ID2)[i]);
    }
  _moduleID_TTreeHits_map = TTh._moduleID_TTreeHits_map;
  _particleID_TTreeHits_map = TTh._particleID_TTreeHits_map;
  _particleID_moduleID_map = TTh._particleID_moduleID_map;

  return *this;
}

//-----------------------------------------------------------------------
template <class Tf>
bool operator == (const TTree_hits<Tf>& TTh1, const TTree_hits<Tf>& TTh2)
//-----------------------------------------------------------------------
{
  bool test = (TTh1._size >= 0);
  test *= (TTh1._size == TTh2._size);

  for (int i=0; i<TTh1._size && test; i++)
    { test *= (TTh1._hit_id[i] == TTh2._hit_id[i]);
      test *= (TTh1._x[i] == TTh2._x[i]);
      test *= (TTh1._y[i] == TTh2._y[i]);
      test *= (TTh1._z[i] == TTh2._z[i]);
      test *= (TTh1._particle_ID[i] == TTh2._particle_ID[i]);
      test *= (TTh1._module_ID[i] == TTh2._module_ID[i]);
      test *= (TTh1._hardware[i] == TTh2._hardware[i]);
      test *= (TTh1._barrel_endcap[i] == TTh2._barrel_endcap[i]);
      test *= (TTh1._particle_ID1[i] == TTh2.particle_ID1[i]);
      test *= (TTh1._particle_ID2[i] == TTh2._particle_ID2[i]);
    }

  return test;
}


//-----------------------------------------------------------------------
template <class Tf>
bool operator != (const TTree_hits<Tf>& TTh1, const TTree_hits<Tf>& TTh2)
//-----------------------------------------------------------------------
{
  return !(TTh1==TTh2);
}


//-----------------------------------
template <class T>
void TTree_hits<T>::get (int i) const
//-----------------------------------
{
  assert (i>=0 && i<_size);
  _position = i;
}


//------------------------------
template <class T>
hit<T> TTree_hits<T>::get_hit ()
//------------------------------
{
  return hit<T> ((*_hit_id)[_position], (*_x)[_position], (*_y)[_position], (*_z)[_position], (*_particle_ID)[_position], (*_module_ID)[_position], (*_hardware)[_position], (*_barrel_endcap)[_position], (*_particle_ID1)[_position], (*_particle_ID2)[_position]);
}


//------------------------------------------
template <class T>
void TTree_hits<T>::branch (TTree* treeHits)
//------------------------------------------
{
  treeHits -> Branch ("hit_id", &_hit_id);
  treeHits -> Branch ("particle_ID", &_particle_ID);
//  std::string vector_Tname = "vector<" + boost::typeindex::type_id<T>().pretty_name() + ">";
//  treeHits -> Branch ("x", vector_Tname.c_str(), &_x);
  treeHits -> Branch ("x", &_x);
  treeHits -> Branch ("y", &_y);
  treeHits -> Branch ("z", &_z);
  treeHits -> Branch ("ID", &_module_ID);
  treeHits -> Branch ("hardware", &_hardware);
  treeHits -> Branch ("barrel_endcap", &_barrel_endcap);
  treeHits -> Branch ("particle_ID1", &_particle_ID1);
  treeHits -> Branch ("particle_ID2", &_particle_ID2);
}


//------------------------------------------------------
template <class T>
void TTree_hits<T>::set_branch_address (TTree* treeHits)
//------------------------------------------------------
{
  treeHits -> SetBranchAddress ("hit_id", &_hit_id);
  treeHits -> SetBranchAddress ("x", &_x);
  treeHits -> SetBranchAddress ("y", &_y);
  treeHits -> SetBranchAddress ("z", &_z);
  treeHits -> SetBranchAddress ("particle_ID", &_particle_ID);
  treeHits -> SetBranchAddress ("ID", &_module_ID);
  treeHits -> SetBranchAddress ("hardware", &_hardware);
  treeHits -> SetBranchAddress ("barrel_endcap", &_barrel_endcap);
  treeHits -> SetBranchAddress ("particle_ID1", &_particle_ID1);
  treeHits -> SetBranchAddress ("particle_ID2", &_particle_ID2);

//_size = _hit_id.size();
//_position = 0;
}


//----------------------------------------
template <class T>
void TTree_hits<T>::push_back (hit<T>& ht)
//----------------------------------------
{
  (*_hit_id).push_back (ht.hit_id());
  (*_x).push_back (ht.x());
  (*_y).push_back (ht.y());
  (*_z).push_back (ht.z());
  (*_particle_ID).push_back (ht.particle_id());
  (*_module_ID).push_back (ht.module_ID());
  (*_hardware).push_back (ht.hardware());
  (*_barrel_endcap).push_back (ht.barrel_endcap());
  (*_particle_ID1).push_back (ht.particle_ID1());
  (*_particle_ID2).push_back (ht.particle_ID2());

  _moduleID_TTreeHits_map.insert (std::pair<uint64_t, int> (ht.module_ID(), _size));
  _particleID_TTreeHits_map.insert (std::pair<uint64_t, int> (ht.particle_id(), _size));
//  create_sorted_map();
  _size++;
//  (*_eta_particle).push_back (ht.eta_particle());
//  (*_particle_pdgId).push_back (ht.particle_pdgId());
}


//----------------------------------------------------
template <class T>
void TTree_hits<T>::save (const std::string& filename)
//----------------------------------------------------
{
  TFile* RootFile = TFile::Open (filename.c_str(), "RECREATE");
  TTree* treeEventHits = new TTree ("TreeEventHits", "Tree containing the hits of an event' features");

  // Set up the branches
  branch (treeEventHits);
  treeEventHits -> Fill();
  RootFile -> cd ();
  treeEventHits -> Write ();
  RootFile -> Close (); // also deletes TTree if not already deleted
  std::cout << "hits root file written in " << filename << std::endl;
}


//----------------------------------------------------
template <class T>
void TTree_hits<T>::read (const std::string& filename)
//----------------------------------------------------
{
  TFile* RootFile = TFile::Open (filename.c_str(), "READ");
  if (!RootFile) throw std::invalid_argument ("Cannot open file " + filename);

  TTree* treeEventHits = (TTree*) RootFile -> Get ("TreeEventHits");
  set_branch_address (treeEventHits);
  treeEventHits -> GetEntry(0);

  RootFile -> Close ();

  _size = (*_hit_id).size();

  for (int i=0; i<_size; i++) {
    _moduleID_TTreeHits_map.insert (std::pair<uint64_t, int> ((*_module_ID)[i], i));
    _particleID_TTreeHits_map.insert (std::pair<uint64_t, int> ((*_particle_ID)[i], i));
  }

  //create_sorted_map ();
}


#endif
