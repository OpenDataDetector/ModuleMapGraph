#include <strip_hit_pair.hpp>
//#include <tuple>

//#include <TMath.h>
//#include <TVector3.h>

//using namespace std;
//using namespace TMath;


//---------------------------------------------------------------------------------------------
template <class T>
strip_hit_pair<T>::strip_hit_pair (const TTree_hits<T>& TThits, const int& ht1, const int& ht2)
//---------------------------------------------------------------------------------------------
{
  _TThits = &TThits;
  if (TThits.R(ht1) < TThits.R(ht2)) {
    hit_in = ht1;
    hit_out = ht2;
  }
  else {
    hit_in = ht2;
    hit_out = ht1;
  }

  bool in_strip_barrel = (TThits.hardware(hit_in) == 2  &&  TThits.barrel_endcap(hit_in) == 0);
  bool out_strip_barrel = (TThits.hardware(hit_out) == 2 && TThits.barrel_endcap(hit_out) == 0);

  if (in_strip_barrel || out_strip_barrel) {
    T tilt_in  = barrel_strip_module_tilt (TThits.layer_disk(hit_in));
    T tilt_out = barrel_strip_module_tilt (TThits.layer_disk(hit_out));
  }

  // 1st iteration

  std::vector<T> edge;
  edge.push_back (_TThits->x_cluster1(hit_out) - _TThits->x_cluster1(hit_in));
  edge.push_back (_TThits->y_cluster1(hit_out) - _TThits->y_cluster1(hit_in));
  edge.push_back (_TThits->z_cluster1(hit_out) - _TThits->z_cluster1(hit_in));
  _Perp = TMath::Sqrt (pow(edge.at(0),2) + pow(edge.at(1),2));

  T theta0 = get_edge_theta (edge);
  double alphaIn0, alphaOut0;
  std::tie (alphaIn0, alphaOut0) = get_edge_alphas (hit_in, hit_out);

  std::vector<T> hIn0, hOut0;
//  if (in_strip_barrel) hIn0 = hit_global_position (hit_in, hit_out, tiltIn, alphaIn0, theta0);
//  if (in_strip_barrel) hIn0 = hit_global_position(hitIn.module, hitIn.cluster1, hitIn.cluster2, tiltIn, alphaIn0, theta0);
//  else hIn0 = hitIn.spoint;

//    if (outStripBarrel) hOut0 = HitPosGlobal(hitOut.module, hitOut.cluster1, hitOut.cluster2,
//					     tiltOut, alphaOut0, theta0);
//    else hOut0 = hitOut.spoint;

}

//---------------------------------------
template <class T>
T strip_hit_pair<T>::Phi (const int& hit)
//---------------------------------------
{
  return _TThits -> x_cluster1(hit) == 0 && _TThits -> y_cluster1(hit) == 0 ? 0 : TMath::ATan2(_TThits -> y_cluster1(hit), _TThits -> x_cluster1(hit));
}

//---------------------------------------
template <class T>
T strip_hit_pair<T>::cot (const T& angle)
//---------------------------------------
{
  T sin = TMath::Sin (angle);
  if (sin) return TMath::Cos (angle) / sin;
  std::cout << "WARNING: StripHitPair::Cot: sin==0. Returning default -9999 value." << std::endl;
  return -9999.;
}

//---------------------------------------------------------------
template <class T>
T strip_hit_pair<T>::barrel_strip_module_tilt (const char& layer)
//---------------------------------------------------------------
{
  T asin = 0;

  switch (layer) {
    case 0: asin = TMath::ASin (-0.226728); break;
    case 1: asin = TMath::ASin (-0.20908); break;
    case 2: asin = TMath::ASin (-0.208772); break;
    case 3: asin = TMath::ASin (-0.191412); break;
  }

  assert (asin); // error in layer number
  return asin;
}

//--------------------------------------------------------------
template <class T>
T strip_hit_pair<T>::get_edge_theta (const std::vector<T>& edge)
//--------------------------------------------------------------
{

  return edge.at(0) == 0 && edge.at(1) == 0 && edge.at(2) == 0 ? 0 : TMath::ATan2 (_Perp, edge.at(2));
}

//---------------------------------------------------------------------------------------
template <class T>
std::tuple<T, T> strip_hit_pair<T>::get_edge_alphas (const int& hitIn, const int& hitOut)
//---------------------------------------------------------------------------------------
{
  // it returns alpha values on the GLOBAL coordinate system
  // w.r.t. the r^hat direction
  T kPI = TMath::Pi();
  T kTWOPI = 2 * kPI;

  T Delta_Phi = Phi (hitOut) - Phi(hitIn);
  if(TMath::IsNaN (Delta_Phi))
    gROOT -> Error ("TVector2::Phi_mpi_pi","function called with NaN");

  while (Delta_Phi >= kPI) Delta_Phi -= kTWOPI;
  while (Delta_Phi < -kPI) Delta_Phi += kTWOPI;

  T sinDPhi = TMath::Sin (Delta_Phi); // TMath::Sin (hitOut.DeltaPhi(hitIn));
  T dT = _Perp;
  T ratio = -9999;
  if (dT) ratio = sinDPhi/dT;
  else {
    std::cout << "WARNING: StripHitPair::GetEdgeAlphas: Transverse distance between hits dT==0. Returning default -9999 alpha values." << std::endl;
    return {-9999, -9999};
  }

  T Perp_hitIn = TMath::Sqrt (pow (_TThits->x_cluster1 (hit_in), 2) + pow(_TThits->y_cluster1 (hit_in), 2));
  T Perp_hitOut = TMath::Sqrt (pow (_TThits->x_cluster1 (hit_out), 2) + pow(_TThits->y_cluster1 (hit_out), 2));

  T rMax = TMath::Max (Perp_hitIn, Perp_hitOut);
  if (TMath::Abs(ratio*rMax) > 1.) {
    std::cout << "ERROR: StripHitPair::GetEdgeAlphas: Computing ASin for out of range value: r x sin(dphi)/dT = " << ratio*rMax
	            << "\t r " << rMax
              << "\t sin(dphi)/dT " << ratio
	            << "\t sin(dphi) " << sinDPhi
	            << "\t dT " << dT
	            << std::endl;
    exit (1);
  }

  return {TMath::ASin (ratio * Perp_hitIn), TMath::ASin (ratio * Perp_hitOut)};
}

/*
template <class T>
std::vector<T> strip_hit_pair<T>::hit_local_position (T alpha, T theta)
//---------------------------------------------------------------------
{
  // inputs (cl1, cl2, alpha, theta) have to be w.r.t.
  // the LOCAL coordinate system at the module,
  // with alpha = alpha_local!
  vector<T> hit;

  T interSensor = 6.42;
  T m1 = TMATH::Tan (-0.0259971);
  T m2 = -m1;
  T y1_0 = TThits -> cluster1_y() - m1 * TThits -> cluste1_z();
  T y2_0 = TThits -> cluster2_y() - m2 * TThits -> cluster_z();

  if (!TMath::Cos (alpha)) {
    std::cout << "WARNING: StripHitPair::HitPosLocal: alpha_local == 90 degrees. Returning default hit position values." << std::endl;
    hit.assign (0., -9999., -9999.);
  }
  else {
    T z1 = (interSensor * TMath::Tan(alpha) - m2 * interSensor * TMath::Cot (theta) / TMath::Cos(alpha) + y1_0 - y2_0) / (2.*m2);
    T double y1 = m1*z1 + y1_0;
    hit.assign (0, y1, z1);
  }

  return hit;
}
*/

/*
template <class T>
std::vector<T> strip_hit_pair<T>::hit_global_position (const std::vector<T>& mod, const int& it1, const int& it2, const T& tilt, const T& alpha, const T& theta)
//--------------------------------------------------------------------------------------------------------------------------------------
{
  // input alpha = alpha_GLOBAL, w.r.t. the r^hat direction
  //_TThits -> get (it);

  phi = Phi (mod);

  TVector3 modRZ = mod;
  modRZ.RotateZ (-1.*mod.Phi());
  cl1  .RotateZ(-1.*mod.Phi());
  cl2  .RotateZ(-1.*mod.Phi());
  
  TVector3 rhat_cl1 = cl1; // rhat_cl1 has to be retrieved here, coord. system at this level
  TVector3 xhat(1., 0., 0.);
  xhat.RotateZ(tilt);
  double tilt_cl1 = xhat.DeltaPhi(rhat_cl1);
  double alpha_m_cl1 = alpha - tilt_cl1;
  
  cl1 -= modRZ;
  cl2 -= modRZ;
  cl1.RotateZ(-1.*tilt);
  cl2.RotateZ(-1.*tilt);

void TVector3::RotateZ(Double_t angle) {
   Double_t s = TMath::Sin(angle);
   Double_t c = TMath::Cos(angle);
   Double_t xx = fX;
   fX = c*xx - s*fY;
   fY = s*xx + c*fY;
}

  // at this point cl1 and cl2 have been transformed to the module local coord. system
  
  // 1st iteration, using alpha_m_cl1
  TVector3 hit = HitPosLocal(cl1, cl2, alpha_m_cl1, theta);
  hit.RotateZ(tilt);
  hit += modRZ;

  // 2nd iteration, using alpha_m_hit1, already enough to get the best possible result
  double tilt_hit1 = xhat.DeltaPhi(hit);
  double alpha_m_hit1 = alpha - tilt_hit1;
  hit = HitPosLocal(cl1, cl2, alpha_m_hit1, theta);
  hit.RotateZ(tilt);
  hit += modRZ;
  
  hit.RotateZ(mod.Phi());
  return hit;
}

/*
double StripHitPair::StripZRangeCut(char hardware, char barrel_endcap, char layer_disk)
{
  if (hardware==2 && barrel_endcap==0) {
    if (layer_disk<=1) return 17.05;
    else return 29.1;
  }
  else return 999.;
}

bool StripHitPair::PassStripZRange(StripHitPair::Hit& hitIn, StripHitPair::Hit& hitOut, TVector3& newSPIn, TVector3& newSPOut)
{
  if (hitIn.hardware==2 && hitIn.barrel_endcap==0) {
    double cut = StripZRangeCut(hitIn.hardware, hitIn.barrel_endcap, hitIn.layer_disk);
    double zrel = Abs(newSPIn.z()-hitIn.cluster1.z());
    if (zrel>cut) return false;
  }
  if (hitOut.hardware==2 && hitOut.barrel_endcap==0) {
    double cut = StripZRangeCut(hitOut.hardware, hitOut.barrel_endcap, hitOut.layer_disk);
    double zrel = Abs(newSPOut.z()-hitOut.cluster1.z());
    if (zrel>cut) return false;
  }
  return true;
}

StripHitPair::StripHitPair(StripHitPair::Hit hitIn, StripHitPair::Hit hitOut)
{
  bool inStripBarrel  = hitIn .hardware==2 && hitIn .barrel_endcap==0;
  bool outStripBarrel = hitOut.hardware==2 && hitOut.barrel_endcap==0;
  
  if (inStripBarrel || outStripBarrel) {
    
    double tiltIn  = BarrelStripModuleTilt(hitIn. layer_disk);
    double tiltOut = BarrelStripModuleTilt(hitOut.layer_disk);
    
    // 1st iteration
    
    double theta0 = GetEdgeTheta(hitIn.cluster1, hitOut.cluster1);
    double alphaIn0, alphaOut0;
    tie(alphaIn0, alphaOut0) = GetEdgeAlphas(hitIn.cluster1, hitOut.cluster1);
    
    TVector3 hIn0, hOut0;
    if (inStripBarrel) hIn0 = HitPosGlobal(hitIn.module, hitIn.cluster1, hitIn.cluster2,
					   tiltIn,  alphaIn0, theta0);
    else hIn0 = hitIn.spoint;
    
    if (outStripBarrel) hOut0 = HitPosGlobal(hitOut.module, hitOut.cluster1, hitOut.cluster2,
					     tiltOut, alphaOut0, theta0);
    else hOut0 = hitOut.spoint;

    
    // 2nd iteration

    theta = GetEdgeTheta(hIn0, hOut0);
    tie(alphaIn, alphaOut) = GetEdgeAlphas(hIn0, hOut0);
  
    if (inStripBarrel) newSpointIn = HitPosGlobal(hitIn.module, hitIn.cluster1, hitIn.cluster2,
						  tiltIn,  alphaIn, theta);
    else newSpointIn = hitIn.spoint;

    if (outStripBarrel) newSpointOut = HitPosGlobal(hitOut.module, hitOut.cluster1, hitOut.cluster2,
						    tiltOut, alphaOut, theta);
    else newSpointOut = hitOut.spoint;
    

    // check compatibility of the hit pair direction with the strip cluster pairs
    passStripRange = PassStripZRange(hitIn, hitOut, newSpointIn, newSpointOut);
  }
  else {
    
    theta    = -9999.;
    alphaIn  = -9999.;
    alphaOut = -9999.;

    newSpointIn  = hitIn .spoint;
    newSpointOut = hitOut.spoint;
    passStripRange = true;
  }
  
}
*/