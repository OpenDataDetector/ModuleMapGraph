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

def clean_module_map(file_in,file_out,filter=True):

    df = ROOT.RDataFrame("TreeModuleTriplet", file_in)

    print(f"Number of triplets : {df.Count().GetValue()}")

    # Remove single occurence
    if filter:
        df = df.Filter("Occurence>1")

    cuts_max = ["detamax_12","detamax_23","diff_dydx_max","diff_dzdr_max","dphimax_12","dphimax_23",
    "phiSlopemax_12","phiSlopemax_23","z0max_12","z0max_23"]

    for c in cuts_max:
        cname= f"{c.replace('max','')}_equal_min_max"
        df = df.Define(cname, f"{c}=={c.replace('max','min')}")
        if filter:
            df = df.Filter(f"{cname}==0")
    if filter:
        print(f"Number of triplets after filtering: {df.Count().GetValue()}")

    df.Snapshot("TreeModuleTriplet",file_out)


if __name__=="__main__":
    file_in = sys.argv[1]
    file_out = sys.argv[2]
    if(len(sys.argv)>3):
        filter = sys.argv[3]
    else:
        filter = False

    print(f"Cleaning module map in {file_in}")
    clean_module_map(file_in,file_out,filter)
    print(f"Cleaned module map saved in {file_out}")
