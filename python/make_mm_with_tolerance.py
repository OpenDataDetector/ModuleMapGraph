#!/usr/bin/env python
#***********************************************************************
#* Module Map Graph library
#* Trace reconstruction in LHC
#* copyright © 2024 VALLIER Alexis
#* Laboratoire des 2 Infinis de Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/


import ROOT
import sys

def make_mm_with_tolerance(file_in,file_out,tolerance):
    """From a minmax module map, add a tolerance on the cut values to take into account the numerical precision"""

    print(f"From file {file_in}, making a new module map adding a tolerance of {tolerance}")

    isTriplet = 'triplets' in file_in

    if isTriplet :
        tree_name = "TreeModuleTriplet"
    else:
        tree_name = "TreeModuleDoublet"

    df = ROOT.RDataFrame(tree_name, file_in)

    cuts_max = ["detamax_12","dphimax_12","phiSlopemax_12","z0max_12"]

    if isTriplet:
        cuts_max += [ c.replace('_12','_23') for c in cuts_max ]
        cuts_max += ["diff_dydx_max","diff_dzdr_max"]

    for c in cuts_max:
        #cname_max= f"{c.replace('max','maxNEW')}"
        #df = df.Define(cname_max, f"{c}*(1+TMath::Sign(1,{c})*{tolerance})")
        df = df.Redefine(c, f"{c}*(1+TMath::Sign(1,{c})*{tolerance})")
        
        c_min = c.replace('max','min')
        #cname_min= f"{c.replace('max','minNEW')}"
        #df = df.Define(cname_min, f"{c_min}*(1-TMath::Sign(1,{c_min})*{tolerance})")
        df = df.Redefine(c_min, f"{c_min}*(1-TMath::Sign(1,{c_min})*{tolerance})")
        
    df.Snapshot(tree_name,file_out)
    print(f"New module map saved in {file_out}")

if __name__=="__main__":

    if(len(sys.argv)!=4):
        print(f"Usage : {sys.argv[0]} <file_in> <file_out> <tolerance")
        sys.exit(1)
    
    file_in = sys.argv[1]
    file_out = sys.argv[2]
    tolerance= sys.argv[3]

    make_mm_with_tolerance(file_in,file_out,tolerance)

    # TreeModuleTriplet->Scan("detamax_12:detamaxNEW_12:detamin_12:detaminNEW_12","","colsize=20 precision=12")