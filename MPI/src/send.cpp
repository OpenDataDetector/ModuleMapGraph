/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2023 COLLARD Christophe
 * copyright © 2023 Centre National de la Recherche Scientifique
 * copyright © 2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for MPI send
#endif

#include <mpi.h>
#include <module_map_triplet>

template <class T, class U>
void send (const module_map_triplet<T,U> MM)
{
    ;
}