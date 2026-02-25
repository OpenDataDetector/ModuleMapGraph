#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* copyright © 2026 VALLIER Alexis
#* Laboratoire des 2 Infinis - Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/


import ROOT
ROOT.EnableImplicitMT()
import pandas as pd
import argparse



def compare_module_maps(new_file,ref_file):
    """
    Compare two module maps, to see if they are equivalent
    """

    isTriplet = 'triplets' in new_file

    if isTriplet :
        tree_name = "TreeModuleTriplet"
    else:
        tree_name = "TreeModuleDoublet"

    mm_new = ROOT.RDataFrame(tree_name,new_file)
    mm_ref = ROOT.RDataFrame(tree_name,ref_file)

    df_new = pd.DataFrame(mm_new.AsNumpy())
    df_ref = pd.DataFrame(mm_ref.AsNumpy())

    cols_to_keep = ['Module1', 'Module2', 'Module3', 'Occurence', 'detamax_12',
       'detamax_23', 'detamin_12', 'detamin_23',
       'diff_dydx_max', 'diff_dydx_min', 'diff_dzdr_max','diff_dzdr_min', 
       'dphimax_12', 'dphimax_23', 'dphimin_12', 'dphimin_23',
       'phiSlopemax_12','phiSlopemax_23', 'phiSlopemin_12', 'phiSlopemin_23',
       'z0max_12', 'z0max_23', 'z0min_12', 'z0min_23'] if isTriplet else ['Module1', 'Module2', 'detamax_12', 'detamin_12', 'dphimax_12', 'dphimin_12', 'phiSlopemax_12','phiSlopemin_12', 'z0max_12', 'z0min_12']
    
    df_new = df_new[cols_to_keep]
    df_ref = df_ref[cols_to_keep]

    cols = ['Module1', 'Module2', 'Module3'] if isTriplet else ['Module1', 'Module2']
    object_name = "triplets" if isTriplet else "doublets"
    name_col = 'object_name'
    df_new[name_col] = df_new[cols].astype(str).apply('_'.join, axis='columns')
    
    df_ref[name_col] = df_ref[cols].astype(str).apply('_'.join, axis='columns')

    

    if df_new.shape[0]!=df_ref.shape[0]:
        print(f"Module maps have different number of {object_name}")
        return False

    if not df_new[name_col].isin(df_ref[name_col]).all():
        print(f"Module maps have different {object_name}: the new module map has some {object_name} that are not in the reference module map")
        return False

    if not df_ref[name_col].isin(df_new[name_col]).all():
        print(f"Module maps have different {object_name}: the reference module map has some {object_name} that are not in the new module map")
        return False

    df_new = df_new.set_index(name_col).sort_index()
    df_ref = df_ref.set_index(name_col).sort_index()

    if not df_new.equals(df_ref):
        print(f"Module maps have same {object_name} but with different cut values")
        return False

    print("Module maps are identical")
    return True


if __name__=="__main__":

    parser = argparse.ArgumentParser(description=
    """Compare two module maps, to see if they are equivalent"""
    )

    parser.add_argument('new_file',help="new module map file to compare",type=str)
    parser.add_argument('ref_file',help="reference module map file to compare against",type=str)

    args=parser.parse_args()
    if compare_module_maps(args.new_file,args.ref_file):
        exit(0)
    else:
        exit(1)