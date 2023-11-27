/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2023 COLLARD Christophe
 * copyright © 2023 Centre National de la Recherche Scientifique
 * copyright © 2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for MPI receive
#endif

#include <mpi.h>
#include <module_map_triplet>


//-----------------------------------------------------------------------------------------------
template <class T>
void receive (module_duet<T>& ModuleDuet, int from_thread, int tag, MPI::Datatype& MPI_data_type)
//-----------------------------------------------------------------------------------------------
{
  MPI::COMM_WORLD.Recv (&ModuleDuet.z0_min(), 1, MPI_data_type, from_thread, tag);
  MPI::COMM_WORLD.Recv (&ModuleDuet.z0_max(), 1, MPI_data_type, from_thread, tag);
  MPI::COMM_WORLD.Recv (&ModuleDuet.dphi_min(), 1, MPI_data_type, from_thread, tag);
  MPI::COMM_WORLD.Recv (&ModuleDuet.dphi_max(), 1, MPI_data_type, from_thread, tag);
  MPI::COMM_WORLD.Recv (&ModuleDuet.phi_slope_min(), 1, MPI_data_type, from_thread, tag);
  MPI::COMM_WORLD.Recv (&ModuleDuet.phi_slope_max(), 1, MPI_data_type, from_thread, tag);
  MPI::COMM_WORLD.Recv (&ModuleDuet.deta_min(), 1, MPI_data_type, from_thread, tag);
  MPI::COMM_WORLD.Recv (&ModuleDuet.deta_max(), 1, MPI_data_type, from_thread, tag);
  std::cout << "RECEIVe" << ModuleDuet.z0_max() << std::endl;
}

//-------------------------------------------------------------------------
template <class T, class U>
void receive (module_triplet<T,U>& ModuleTriplet, int from_thread, int tag)
//-------------------------------------------------------------------------
{
  MPI::COMM_WORLD.Recv (&ModuleTriplet.occurence(), 1, MPI::UNSIGNED, from_thread, tag);

  MPI::Datatype cut_type = MPI::BYTE.Create_hvector (1, sizeof(U), 1);
  cut_type.Commit();
  MPI::COMM_WORLD.Recv (&ModuleTriplet.diff_dydx_min(), 1, cut_type, from_thread, tag);
  MPI::COMM_WORLD.Recv (&ModuleTriplet.diff_dydx_max(), 1, cut_type, from_thread, tag);
  MPI::COMM_WORLD.Recv (&ModuleTriplet.diff_dzdr_min(), 1, cut_type, from_thread, tag);
  MPI::COMM_WORLD.Recv (&ModuleTriplet.diff_dzdr_max(), 1, cut_type, from_thread, tag);
  cut_type.Free();
  exit(0); // complete this with module duet MPI_send
}

//-------------------------------------------------------------------------------------------------------
template <class T, class U>
void receive (module_triplet<T,U>& ModuleTriplet, int from_thread, int tag, MPI::Datatype& MPI_data_type)
//-------------------------------------------------------------------------------------------------------
{
  MPI::COMM_WORLD.Recv (&ModuleTriplet.occurence(), 1, MPI::UNSIGNED, from_thread, tag);
  MPI::COMM_WORLD.Recv (&ModuleTriplet.diff_dydx_min(), 1, MPI_data_type, from_thread, tag);
  MPI::COMM_WORLD.Recv (&ModuleTriplet.diff_dydx_max(), 1, MPI_data_type, from_thread, tag);
  MPI::COMM_WORLD.Recv (&ModuleTriplet.diff_dzdr_min(), 1, MPI_data_type, from_thread, tag);
  MPI::COMM_WORLD.Recv (&ModuleTriplet.diff_dzdr_max(), 1, MPI_data_type, from_thread, tag);

  receive (ModuleTriplet.modules12(), from_thread, tag, MPI_data_type);
  receive (ModuleTriplet.modules23(), from_thread, tag, MPI_data_type);
}

//--------------------------------------------------------------------------------
template <class T, class U>
void receive (module_map_triplet<T,U>& ModuleMapTriplet, int from_thread, int tag)
//--------------------------------------------------------------------------------
{
  int nb_threads = MPI::COMM_WORLD.Get_size();
  int my_rank = MPI::COMM_WORLD.Get_rank();
  assert (from_thread>=0 && from_thread<nb_threads);

  // send module map size
  int size;
  MPI::COMM_WORLD.Recv (&size, 1, MPI::INT, from_thread, tag);
  std::cout << "received size of MM = " << size << std::endl;

  MPI::Datatype MPI_data_type = MPI::BYTE.Create_hvector (1, sizeof(U), 1);
  MPI_data_type.Commit();
size = 1;

  std::vector<uint64_t> triplet(3);
  for (int i=0; i< size; i++) {
//    triplet = MMentry.first;
    MPI::COMM_WORLD.Recv (&triplet[0], 3, MPI_UNSIGNED_LONG, from_thread, tag);
    module_triplet<T,U> ModuleTriplet;
    receive (ModuleTriplet, from_thread, tag, MPI_data_type);
        std::cout << "proc # " << my_rank << " (master) received triplet: " << triplet[0] << "," << triplet[1] << "," << triplet[2] << " / " << ModuleTriplet.occurence() << " / " << ModuleTriplet.diff_dydx_min() << "  // " << ModuleTriplet.modules12().z0_max() << std::endl;   
//    MPI::COMM_WORLD.Send (&MMentry.first, 3, MPI::UNSIGNED_LONG, to_thread, tag);
//    MPI::COMM_WORLD.Send (&MMentry.first, 3, MPI::UNSIGNED_LONG, to_thread, tag);
  }

  MPI_data_type.Free();
}