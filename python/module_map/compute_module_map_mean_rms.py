#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* copyright © 2024 VALLIER Alexis
#* Laboratoire des 2 Infinis de Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

import ROOT
import argparse

def compute_mean_rms(file_in,file_out,threshold_factor_rms=0,tolerance=0):
    """
    From one module map with sum and sumSq of features, compute the mean and rms
    If a rms threshold factor is provided, the min/max values in the module map
    are replaced by the capped mean +/- n*rms values
    """

    print(f"Reading module maps in {file_in}")

    isTriplet = 'triplets' in file_in

    if isTriplet :
        tree_name = "TreeModuleTriplet"
    else:
        tree_name = "TreeModuleDoublet"

    df = ROOT.RDataFrame(tree_name, file_in)

    # Add tolerance to min/max if needed
    # ----------------------------------
    if tolerance > 0:
        print(f"Applying a tolerance on min/max of {tolerance}")

        cuts_max = ["detamax_12","dphimax_12","phiSlopemax_12","z0max_12"]

        if isTriplet:
            cuts_max += [ c.replace('_12','_23') for c in cuts_max ]
            cuts_max += ["diff_dydx_max","diff_dzdr_max"]

        for c in cuts_max:
            df = df.Redefine(c, f"{c}*(1+TMath::Sign(1,{c})*{tolerance})")
            
            c_min = c.replace('max','min')
            df = df.Redefine(c_min, f"{c_min}*(1-TMath::Sign(1,{c_min})*{tolerance})")

    # Compute the mean and rms
    # -------------------------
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
    
    
    # Define the new min/max field with the capped mean/rms values
    # ------------------------------------------------------------
    if threshold_factor_rms>0:

        print(f"Replacing min/max values by the capped mean +/- {threshold_factor_rms}*rms values")

        cuts_max = ["detamax_12","dphimax_12","phiSlopemax_12","z0max_12"]

        if isTriplet:
            cuts_max += [ c.replace('_12','_23') for c in cuts_max ]
            cuts_max += ["diff_dydx_max","diff_dzdr_max"]

        for c in cuts_max:

            if "diff" in c:
                mean_name=c.replace("max","mean")
                rms_name=c.replace("max","rms")
            else:
                mean_name=f"{c.replace('max','')}_mean"
                rms_name=f"{c.replace('max','')}_rms"

            df = df.Redefine(c, f"TMath::Min({c},{mean_name}+{rms_name}*{threshold_factor_rms})")
            
            c_min = c.replace('max','min')
            df = df.Redefine(c_min, f"TMath::Max({c_min},{mean_name}-{rms_name}*{threshold_factor_rms})")
            
    df.Snapshot(tree_name,file_out)
    print(f"New module map saved in {file_out}")


if __name__=="__main__":

    parser = argparse.ArgumentParser(description=
    """From one module map with sum and sumSq of features, compute the mean and rms
    If a rms threshold factor is provided, the min/max values in the module map
    are replaced by the capped mean +/- n*rms values"""
    )

    parser.add_argument('-i',"--inputFile",type=str,required=True)
    parser.add_argument('-o',"--outputFile",type=str,required=True)
    parser.add_argument('-n',"--threshold_factor_rms",type=float,default=0)
    parser.add_argument('-t',"--tolerance",type=float,default=0)

    args=parser.parse_args()

    compute_mean_rms(args.inputFile,args.outputFile,args.threshold_factor_rms,args.tolerance)