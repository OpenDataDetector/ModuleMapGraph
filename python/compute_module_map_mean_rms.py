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

def compute_mean_rms(file_in,file_out):
    """From one module map with sum and sumSq of features, compute the mean and rms"""

    print(f"Reading module maps in {file_in}")
    df = ROOT.RDataFrame("TreeModuleTriplet", file_in)

    print(f"Computing features mean and rms, saving in {file_out}")

    features_doublet= ['z0','dphi','phiSlope','deta']
    features_triplet= ['diff_dydx', 'diff_dzdr']

    for feat in features_doublet:

        for ext in ['12','23']: 
            mean_name=f"{feat}_{ext}_mean"
            mean_formula=f"{feat}sum_{ext}/Occurence"

            rms_name=f"{feat}_{ext}_rms"
            rms_formula=f"TMath::Sqrt({feat}sumSq_{ext}/Occurence-{feat}sum_{ext}*{feat}sum_{ext}/Occurence/Occurence)"
            
            df = df.Define(mean_name, mean_formula)
            df = df.Define(rms_name, rms_formula)

    for feat in features_triplet:
        mean_name=f"{feat}_mean"
        mean_formula=f"{feat}_sum/Occurence"

        rms_name=f"{feat}_rms"
        rms_formula=f"TMath::Sqrt({feat}_sumSq/Occurence-{feat}_sum*{feat}_sum/Occurence/Occurence)"
    
        df = df.Define(mean_name, mean_formula)
        df = df.Define(rms_name, rms_formula)
    
    
    df.Snapshot("TreeModuleTriplet",file_out)


if __name__=="__main__":
    file_in = sys.argv[1]
    file_out = sys.argv[2]
    compute_mean_rms(file_in,file_out)