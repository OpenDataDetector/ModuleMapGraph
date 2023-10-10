#include <strip_hit_pair.hpp>


//----------------------------------
template <class T>
strip_hit_pair<T>::strip_hit_pair ()
//----------------------------------
{
  _hit_in = _hit_out = 0;
}

//----------------------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
strip_hit_pair<T>::strip_hit_pair (const TTree_hits<T>& TThits, const int& ht1, const int& ht2, const std::vector<T>& in_module, const std::vector<T>& out_module)
//----------------------------------------------------------------------------------------------------------------------------------------------------------------
{
  _TThits = &TThits;
  if (TThits.R(ht1) < TThits.R(ht2)) {
    _hit_in = ht1;
    _hit_out = ht2;
  }
  else {
    _hit_in = ht2;
    _hit_out = ht1;
  }

  bool in_strip_barrel = (TThits.hardware(_hit_in) == "STRIP"  &&  TThits.barrel_endcap(_hit_in) == 0);
  bool out_strip_barrel = (TThits.hardware(_hit_out) == "STRIP" && TThits.barrel_endcap(_hit_out) == 0);


  if (in_strip_barrel || out_strip_barrel) {
    T tilt_in  = barrel_strip_module_tilt (TThits.layer_disk(_hit_in));
    T tilt_out = barrel_strip_module_tilt (TThits.layer_disk(_hit_out));

    // 1st iteration

    std::vector<T> edge;
    edge.push_back (_TThits->x_cluster1(_hit_out) - _TThits->x_cluster1(_hit_in));
    edge.push_back (_TThits->y_cluster1(_hit_out) - _TThits->y_cluster1(_hit_in));
    edge.push_back (_TThits->z_cluster1(_hit_out) - _TThits->z_cluster1(_hit_in));
    _Perp = sqrt (pow(edge.at(0),2) + pow(edge.at(1),2));

    T theta0 = get_edge_theta (edge);
    std::cout << "theta0 = " << theta0 << std::endl;
//    exit(0);

    T alphaIn0, alphaOut0;
    std::tie (alphaIn0, alphaOut0) = get_edge_alphas ();
    std::cout << "alpha IN 0 = " << alphaIn0 << std::endl;
    std::cout << "alpha OUT 0 = "<< alphaOut0 << std::endl;
//    exit(0);

    std::cout << "module in = " << in_module << std::endl;
    std::vector<T> hIn0, hOut0;
    if (in_strip_barrel) hIn0 = hit_global_position (in_module, _hit_in, tilt_in, alphaIn0, theta0);
//  if (in_strip_barrel) hIn0 = hit_global_position(hitIn.module, hitIn.cluster1, hitIn.cluster2, tiltIn, alphaIn0, theta0);
    else hIn0 = _new_spoint_in;
    std::cout << "htIn0" << std::endl;
    std::cout << hIn0 << std::endl;
    if (in_strip_barrel) exit(0);

    if (out_strip_barrel) hOut0 = hit_global_position (out_module, _hit_out, tilt_in, alphaIn0, theta0);\
    else hOut0 = _new_spoint_out;
//    if (outStripBarrel) hOut0 = HitPosGlobal(hitOut.module, hitOut.cluster1, hitOut.cluster2,
//					     tiltOut, alphaOut0, theta0);
//    else hOut0 = hitOut.spoint;
  }
  else {
//    _theta = -9999;
//    _alpha_in = -9999;
//    _alpha_out = -9999;
    _new_spoint_in.push_back (_TThits -> x(_hit_in));
    _new_spoint_in.push_back (_TThits -> y(_hit_in));
    _new_spoint_in.push_back (_TThits -> z(_hit_in));
    _new_spoint_out.push_back (_TThits -> x(_hit_out));
    _new_spoint_out.push_back (_TThits -> y(_hit_out));
    _new_spoint_out.push_back (_TThits -> z(_hit_out));
     //, _TThits -> y(ht1), _TThits -> z(ht1);
//    newSpointIn  = hitIn .spoint;
//    newSpointOut = hitOut.spoint;
//    passStripRange = true;
  }
  _Perp_in = sqrt (pow(_new_spoint_in.at(0),2) + pow(_new_spoint_in.at(1),2));
  _Perp_out = sqrt (pow(_new_spoint_out.at(0),2) + pow(_new_spoint_out.at(1),2));
//  std::cout << _new_spoint_in << std::endl;
//  std::cout << _new_spoint_out << std::endl;
}

//--------------------------------------
template <class T>
T strip_hit_pair<T>::Eta (const int& ht)
//--------------------------------------
{
  T norm = sqrt (pow (_TThits -> x(ht), 2) + pow (_TThits -> y(ht), 2) + pow (_TThits -> z(ht), 2));
  T cos_theta = !norm ? 1 : _TThits -> z(ht) / norm;

   if (pow(cos_theta, 2) < 1) return -0.5 * TMath::Log ((1.0-cos_theta) / (1.0+cos_theta));
   if (! _TThits -> _TThits -> z(ht)) return 0;
   //Warning("PseudoRapidity","transvers momentum = 0! return +/- 10e10");
   if (_TThits -> z(ht) > 0) return 10e10;
   else return -10e10;
}

//---------------------------
template <class T>
T strip_hit_pair<T>::d_eta ()
//---------------------------
{
  T deta;
  data_type2 norm = sqrt (pow (_new_spoint_out.at(0), 2) + pow (_new_spoint_out.at(1), 2) + pow (_new_spoint_out.at(2), 2));
  data_type2 cos_theta = !norm ? 1 : (data_type2) _new_spoint_out.at(2) / norm;

  if (pow (cos_theta, 2) < 1) deta = -0.5 * log ((1 - cos_theta) / (1 + cos_theta));
  else if (!_new_spoint_out.at(2)) deta = 0;
  //Warning("PseudoRapidity","transverse momentum = 0! return +/- 10e10");
       else if (_new_spoint_out.at(2) > 0) deta = 10e10;
            else deta= -10e10;

  norm = sqrt (pow (_new_spoint_in.at(0), 2) + pow (_new_spoint_in.at(1), 2) + pow (_new_spoint_in.at(2), 2));
  cos_theta = !norm ? 1 : (data_type2) _new_spoint_in.at(2) / norm;

  if (pow (cos_theta, 2) < 1) deta -= -0.5 * log ((1 - cos_theta) / (1 + cos_theta));
  else if (_new_spoint_in.at(2) > 0) deta -= 10e10;
  else if (_new_spoint_in.at(2) < 0) deta-= -10e10;

  return deta;
}

//-------------------------------------------
template <class T>
T strip_hit_pair<T>::eta (const TVector3& ht)
//-------------------------------------------
{
//  std::cout << "----------------------------------------" << std::endl;
//  std::cout << std::setprecision(8) << ht.x() << std::endl;
//  std::cout << std::setprecision(8) << ht.y() << std::endl;
//  std::cout << std::setprecision(8) << ht.z() << std::endl;
//  std::cout << "x = " << std::setprecision (8) << ht.x() << std::endl;
//  std::cout << "y = " << std::setprecision (8) << ht.y() << std::endl;
//  std::cout << "z = " << std::setprecision (8) << ht.z() << std::endl;
//  TVector3 v (ht.x(), ht.y(), ht.z());
//  T norm2 = pow(ht.x(),2) + pow(ht.y(),2) + pow(ht.z(),2);
  data_type2 norm = sqrt (pow ((data_type2) ht.x(), 2) + pow ((data_type2)  ht.y(), 2) + pow ((data_type2) ht.z(), 2));
  //data_type2 norm = sqrt ((data_type2) ht.x() * (data_type2) ht.x() + (data_type2)  ht.y() * (data_type2) ht.y() + (data_type2) ht.z() * (data_type2) ht.z());
//  std::cout << "norm2 = " << std::setprecision (10) << norm2 << std::endl;
//  std::cout << "Mag2  = " << std::setprecision (10) << v.Mag2() << std::endl;
//  std::cout << "Test norm2 : " << sqrt (pow(norm2 - v.Mag2(), 2) / pow(norm2,2)) << std::endl;
//  std::cout << "norm = " << std::setprecision (10) << norm << std::endl;
//  std::cout << "Mag  = " << std::setprecision (10) << v.Mag() << std::endl;
//  std::cout << "delta = " << sqrt (pow (norm - v.Mag(),2) / pow (norm, 2)) << std::endl;
//  T norm2 = (ht.x() * ht.x() + ht.y() * ht.y() + ht.z() * ht.z());
  data_type2 cos_theta = !norm ? 1 : (data_type2) ht.z() / norm;

   if (pow (cos_theta, 2) < 1) return -0.5 * TMath::Log ((1 - cos_theta) / (1 + cos_theta));
   if (!ht.z()) return 0;
   //Warning("PseudoRapidity","transverse momentum = 0! return +/- 10e10");
   if (ht.z() > 0) return 10e10;
   else return -10e10;
}

//---------------------------------------
template <class T>
T strip_hit_pair<T>::Phi (const int& hit)
//---------------------------------------
{
  return _TThits -> x_cluster1(hit) == 0 && _TThits -> y_cluster1(hit) == 0 ? 0 : TMath::ATan2(_TThits -> y_cluster1(hit), _TThits -> x_cluster1(hit));
}

//--------------------------------------------------
template <class T>
T strip_hit_pair<T>::Phi (const std::vector<T>& hit)
//--------------------------------------------------
{
  return (!hit.at(0) && !hit.at(1)) ? 0 : TMath::ATan2(hit.at(1), hit.at(0));
}

//--------------------------------------------------------------
template <class T>
T strip_hit_pair<T>::delta_phi (const T& hitOut, const T& hitIn)
//--------------------------------------------------------------
{
  T kPI = TMath::Pi();
  T kTWOPI = 2 * kPI;

  T Delta_Phi = Phi (hitOut) - Phi(hitIn);
  if(TMath::IsNaN (Delta_Phi))
    gROOT -> Error ("TVector2::Phi_mpi_pi","function called with NaN");

  else {
    while (Delta_Phi >= kPI) Delta_Phi -= kTWOPI;
    while (Delta_Phi < -kPI) Delta_Phi += kTWOPI;
  }

  return Delta_Phi;
}

//----------------------------------------------------------------------------------------
template <class T>
T strip_hit_pair<T>::delta_phi (const std::vector<T>& hitOut, const std::vector<T>& hitIn)
//----------------------------------------------------------------------------------------
{
  T kPI = TMath::Pi();
  T kTWOPI = 2 * kPI;

  T Delta_Phi = Phi (hitOut) - Phi(hitIn);
  if(TMath::IsNaN (Delta_Phi))
    gROOT -> Error ("TVector2::Phi_mpi_pi","function called with NaN");

  else {
    while (Delta_Phi >= kPI) Delta_Phi -= kTWOPI;
    while (Delta_Phi < -kPI) Delta_Phi += kTWOPI;
  }

  return Delta_Phi;
}

//---------------------------
template <class T>
T strip_hit_pair<T>::d_phi ()
//---------------------------
{
  T kPI = TMath::Pi();
  T kTWOPI = 2 * kPI;

  T Delta_Phi = Phi (_new_spoint_out) - Phi (_new_spoint_in);
  if(TMath::IsNaN (Delta_Phi))
    gROOT -> Error ("TVector2::Phi_mpi_pi","function called with NaN");

  else {
    while (Delta_Phi >= kPI) Delta_Phi -= kTWOPI;
    while (Delta_Phi < -kPI) Delta_Phi += kTWOPI;
  }

  return Delta_Phi;
}

//---------------------------------------------------------------------------------------
template <class T>
std::vector<T> strip_hit_pair<T>::rotate_z_axis (const std::vector<T>& v, const T& angle)
//---------------------------------------------------------------------------------------
{
  T sin = std::sin (angle);
  T cos = std::cos (angle);

  std::vector<T> v_rot;
  v_rot.push_back (cos * v.at(0) - sin * v.at(1));
  v_rot.push_back (sin * v.at(0) + cos * v.at(1));
  v_rot.push_back (v.at(2));

  return v_rot;
}

//--------------------------------------------------------------------------------------------------
template <class T>
std::vector<T> strip_hit_pair<T>::rotate_z_axis (const T& x, const T& y, const T& z, const T& angle)
//--------------------------------------------------------------------------------------------------
{
  T sin = std::sin (angle);
  T cos = std::cos (angle);

  std::vector<T> v_rot;
  v_rot.push_back (cos * x - sin * y);
  v_rot.push_back (sin * x + cos * y);
  v_rot.push_back (z);

  return v_rot;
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

//----------------------------------------------------
template <class T>
std::tuple<T, T> strip_hit_pair<T>::get_edge_alphas ()
//----------------------------------------------------
{
  // it returns alpha values on the GLOBAL coordinate system
  // w.r.t. the r^hat direction
  T Delta_Phi = delta_phi (_hit_out, _hit_in);
  std::cout << "Delta Phi = " << Delta_Phi << std::endl;
//  exit(0);

  T sinDPhi = TMath::Sin (Delta_Phi); // TMath::Sin (hitOut.DeltaPhi(hitIn));
  T dT = _Perp;
  T ratio = -9999;
  if (dT) ratio = sinDPhi/dT;
  else {
    std::cout << "WARNING: strip_hit_pair::get_edge_alphas: Transverse distance between hits dT==0. Returning default -9999 alpha values." << std::endl;
    exit(0);
    return {-9999, -9999};
  }

  T Perp_hitIn = TMath::Sqrt (pow (_TThits->x_cluster1 (_hit_in), 2) + pow(_TThits->y_cluster1 (_hit_in), 2));
  T Perp_hitOut = TMath::Sqrt (pow (_TThits->x_cluster1 (_hit_out), 2) + pow(_TThits->y_cluster1 (_hit_out), 2));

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

//-----------------------------------------------------------------------------------------------------------------------------------------
template <class T>
std::vector<T> strip_hit_pair<T>::hit_local_position (const std::vector<T>& cl1, const std::vector<T>& cl2, const T& alpha, const T& theta)
//-----------------------------------------------------------------------------------------------------------------------------------------
{
  // inputs (cl1, cl2, alpha, theta) have to be w.r.t.
  // the LOCAL coordinate system at the module,
  // with alpha = alpha_local!
  std::vector<T> hit {0};

  T interSensor = 6.42;
  T m1 = TMath::Tan (-0.0259971);
  T m2 = -m1;
  T y1_0 = cl1.at(1) - m1 * cl1.at(2);
  T y2_0 = cl2.at(1) - m2 * cl2.at(3);

  if (!TMath::Cos (alpha)) {
    std::cout << "WARNING: strip_hit_pair::Hit_local_position: alpha_local == 90 degrees. Returning default hit position values." << std::endl;
    hit.push_back (-9999);
    hit.push_back (-9999);
  }
  else {
    T z1 = (interSensor * TMath::Tan(alpha) - m2 * interSensor * cot (theta) / TMath::Cos(alpha) + y1_0 - y2_0) / (2.*m2);
    T y1 = m1*z1 + y1_0;
    hit.push_back (y1);
    hit.push_back (z1);
  }

  return hit;
}


//------------------------------------------------------------------------------------------------------------------------------------------------
template <class T>
std::vector<T> strip_hit_pair<T>::hit_global_position (const std::vector<T>& module, const int& it, const T& tilt, const T& alpha, const T& theta)
//------------------------------------------------------------------------------------------------------------------------------------------------
{
  // input alpha = alpha_GLOBAL, w.r.t. the r^hat direction
  //_TThits -> get (it);
  std::cout << "new global position" << std::endl;

  T phi = - Phi (module);
 
  std::vector<T> modRZ = rotate_z_axis (module, phi);
//  modRZ.RotateZ (-1.*mod.Phi());
  std::cout << _TThits -> x_cluster1 (it) << "," << _TThits -> y_cluster1 (it) << "," << _TThits -> z_cluster1 (it) << std::endl;
  std::cout << _TThits -> x_cluster2 (it) << "," << _TThits -> y_cluster2 (it) << "," << _TThits -> z_cluster2 (it) << std::endl;
//  exit(0);
  std::vector<T> cl1 = rotate_z_axis (_TThits -> x_cluster1 (it), _TThits -> y_cluster1 (it), _TThits -> z_cluster1 (it), phi);
  std::vector<T> cl2 = rotate_z_axis (_TThits -> x_cluster2 (it), _TThits -> y_cluster2 (it), _TThits -> z_cluster2 (it), phi);
  std::vector<T> xhat = rotate_z_axis ((T) 1, 0, 0, tilt);

  T tilt_cl1 = delta_phi (xhat, cl1);
  T alpha_m_cl1 = alpha - tilt_cl1;

  std::cout << "cluster1 after rotation" << std::endl;
  for (auto x : cl1)
    std::cout << x << ", ";
  std::cout << std::endl;
  std::cout << "cluster2 after rotation" << std::endl;
  for (auto x : cl2)
    std::cout << x << ", ";
  std::cout << std::endl;
  std::cout << "modRZ" << std::endl;
  for (auto x : modRZ)
    std::cout << x << ", ";
  std::cout << std::endl;
//  exit(0);

  std::transform (cl1.begin(), cl1.end(), modRZ.begin(), cl1.begin(), std::minus<T>());
  std::transform (cl2.begin(), cl2.end(), modRZ.begin(), cl2.begin(), std::minus<T>());
  for (auto x : cl1)
    std::cout << x << ", ";
  std::cout << std::endl;
  for (auto x : cl2)
    std::cout << x << ", ";
  std::cout << std::endl;
  exit(0);

  cl1 = rotate_z_axis (cl1, -tilt);
  cl2 = rotate_z_axis (cl2, -tilt);

  // at this point cl1 and cl2 have been transformed to the module local coord. system

  // 1st iteration, using alpha_m_cl1
  std::vector<T> hit = hit_local_position (cl1, cl2, alpha_m_cl1, theta);
  hit = rotate_z_axis (hit, tilt);
  std::transform (hit.begin(), hit.end(), modRZ.begin(), hit.begin(), std::plus<T>());

  // 2nd iteration, using alpha_m_hit1, already enough to get the best possible result
  T tilt_hit1 = delta_phi (xhat, hit);
  T alpha_m_hit1 = alpha - tilt_hit1;
  std::vector<T> local = hit_local_position (cl1, cl2, alpha_m_hit1, theta);
  std::transform (hit.begin(), hit.end(), local.begin(), hit.begin(), std::minus<T>());
  hit = rotate_z_axis (hit, tilt);
  std::transform (hit.begin(), hit.end(), modRZ.begin(), hit.begin(), std::plus<T>());
  hit = rotate_z_axis (hit, Phi(-phi));
  for (auto x : hit)
    std::cout << x << ", ";
  std::cout << std::endl;
  exit(0);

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