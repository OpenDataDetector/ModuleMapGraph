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
# ROOT.EnableImplicitMT()
import argparse
import numpy as np
import pandas as pd

def compute_doublets_mm_from_triplets_mm(triplets_mm_file,nTriplets=-1):
    """
    From one Triplets module map, compute the unified doublets module map
    ie from all doublets in triplets, take the "global" min/max for the
    doublets cuts 
    """

    print(f"Reading input triplets module map from {triplets_mm_file}")
    file_triplets = ROOT.TFile(triplets_mm_file)
    tree_triplets = file_triplets.Get("TreeModuleTriplet")
    tree_triplets.SetBranchStatus("*sum*",False)

    # Consider only doublets cuts
    cuts_12 = ["detamax_12","dphimax_12","phiSlopemax_12","z0max_12"]
    cuts_23 = [ c.replace('_12','_23') for c in cuts_12 ]

    cuts_12 += [ c.replace('max','min') for c in cuts_12 ]    
    cuts_23 += [ c.replace('max','min') for c in cuts_23 ]    


    #print(f"DEBUG : cuts {len(cuts_12)} {len(cuts_23)}")

    Nentries = tree_triplets.GetEntries()
    freq = int(Nentries*0.1)


    doublets_12 = dict()
    doublets_23 = dict()

    # Collect from root file all doublets in two dictionaries _12 and _23
    # -------------------------------------------------------------------
    i=0
    tmp_12 = dict()
    tmp_23 = dict()
    mmg_min_version = 0.

    for e in tree_triplets:

        if nTriplets>0 and i>=nTriplets:
            break

        if i%freq==0 :
            print(f"{(100.0*i)/Nentries:.0f}% processed")

        mmg_min_version = e.MMG_min_version
        module1 = e.Module1
        module2 = e.Module2
        module3 = e.Module3

        ij_12 = (module1,module2)
        ij_23 = (module2,module3)
        
        if ij_12 in doublets_12:
            for c in cuts_12:
                tmp_12[c] = max(doublets_12.get(ij_12).get(c), getattr(e,c)) if "max" in c else min(doublets_12.get(ij_12).get(c), getattr(e,c))
        else:
            tmp_12 = { c:getattr(e,c) for c in cuts_12} 
            
        if ij_23 in doublets_23:
            for c in cuts_23:
                tmp_23[c.replace('_23','_12')] = max(doublets_23.get(ij_23).get(c.replace('_23','_12')), getattr(e,c)) if "max" in c else min(doublets_23.get(ij_23).get(c.replace('_23','_12')), getattr(e,c))
        else:
            tmp_23 = { c.replace('_23','_12'):getattr(e,c) for c in cuts_23} 

        doublets_12[(module1,module2)] = tmp_12.copy()
        doublets_23[(module2,module3)] = tmp_23.copy()
        
        tmp_12.clear()
        tmp_23.clear()

        i+=1

    print(f"{i} of {Nentries} entries processed")

    print(f"Number of '_12' doublets: {len(doublets_12)}")
    print(f"Number of '_23' doublets: {len(doublets_23)}")


    # Make the unified doublet MM, merging the two _12 and _23 dictionaries
    # ---------------------------------------------------------------------
    doublets = dict()
    tmp = dict()

    print("Making unified doublets Module Map")

    # First considering _12 doublets, checking if also present in _23 doublets
    for ij in doublets_12:    

        # Take min or max of doublets cuts among the same doublets seen in triplets
        for c in cuts_12:
            if ij in doublets_23:
                tmp[c] = max(doublets_12.get(ij).get(c), doublets_23.get(ij).get(c)) if "max" in c else min(doublets_12.get(ij).get(c), doublets_23.get(ij).get(c))
            else:
                tmp[c] = doublets_12.get(ij).get(c)

        doublets[ij] = tmp.copy()
        tmp.clear()

    # Then considering doublets only present in _23 category, that were not yet considered
    for ij in doublets_23:

        if ij in doublets_12:
            #already processed
            continue
        else:
            for c in cuts_12:
                tmp[c] = doublets_23.get(ij).get(c)

            doublets[ij] = tmp.copy()
            tmp.clear()

    print(f"Number of doublets in unified doublets maps: {len(doublets)}")

    if nTriplets<200 and nTriplets>0:
        common_doublets = list( set(doublets_12.keys()) & set(doublets_23) )
        print("Common doublets between _12 and _23:")
        print(common_doublets)
        
        for ij in common_doublets:
            print(50*"_")
            print(doublets_12.get(ij))
            print(50*"-")
            print(doublets_23.get(ij))
            print(50*"-")
            print(doublets.get(ij))
            print(20*"_")

    # Save the new module map in a TTree
    # ----------------------------------
    print("Saving doublets module map in ROOT TTree")
    MMG_min_version = [ mmg_min_version ] * len(doublets)
    module1 = []
    module2 = []
    for m in doublets:
        module1.append(m[0]) 
        module2.append(m[1])

    modules = { "Module1":np.array(module1,dtype=np.uint64), 
                "Module2":np.array(module2,dtype=np.uint64), 
                "MMG_min_version": np.array(MMG_min_version,dtype=np.float32) }

    cuts = { c:[] for c in cuts_12}

    for doublet in doublets.values():
        for cname,cval in doublet.items():
            cuts[cname].append(cval)

    cuts = { bname:np.array(branch,dtype=np.float64) for bname,branch in cuts.items() }

    doublets_for_root = modules | cuts
    # to do make sure module index are g and not L
    doublets_for_root = { bname:branch for bname,branch in doublets_for_root.items()}

    pdf = pd.DataFrame(doublets_for_root)
    pdf = pdf.sort_values(["Module1", "Module2"], ignore_index=True)
    mm = { col: pdf[col].to_numpy() for col in pdf.columns }

    rdf = ROOT.RDF.FromNumpy(mm)
    
    rdf = rdf.Redefine("Module1", "static_cast<ULong_t>(Module1)")
    rdf = rdf.Redefine("Module2", "static_cast<ULong_t>(Module2)")

    doublets_mm_file = triplets_mm_file.replace("triplets","doublets")
    rdf.Snapshot("TreeModuleDoublet",doublets_mm_file)
    print(f"Doublets module map saved in {doublets_mm_file}")
    
if __name__=="__main__":

    parser = argparse.ArgumentParser(description=
    """
    From one Triplets module map, compute the unified doublets module map
    ie from all doublets in triplets, take the "global" min/max for the
    doublets cuts
    """
    )

    parser.add_argument('-i',"--inputFile",type=str,required=True)
    parser.add_argument('-n','--nTriplets',help="Maximum number of triplets to considered (for debug purpose only)",default=-1,type=int)
    args=parser.parse_args()

    compute_doublets_mm_from_triplets_mm(args.inputFile,args.nTriplets)