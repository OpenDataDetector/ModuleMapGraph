#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* copyright © 2026 VALLIER Alexis
#* Laboratoire des 2 Infinis de Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

import ROOT
import argparse

def convert_to_float(file_in):
    """
    Convert one module map file with Double_t branches to Float_t
    """

    print(f"Reading module maps in {file_in}")

    isTriplet = 'triplets' in file_in

    if isTriplet :
        tree_name = "TreeModuleTriplet"
    else:
        tree_name = "TreeModuleDoublet"

    df = ROOT.RDataFrame(tree_name, file_in)

    # Convert all branches to float
    # -----------------------------

    for b in df.GetColumnNames():
        if b not in ["Module1","Module2","Module3","Occurrence"]:
            df = df.Redefine(b, f"static_cast<Float_t>({b})")

    # Save the new module map
    # -----------------------
    if isTriplet:
        file_out = file_in.replace('.triplets.root','_float.triplets.root')
    else:
        file_out = file_in.replace('.doublets.root','_float.doublets.root')

    print(f"Saving converted to Float_t module maps in {file_out}")
    df.Snapshot(tree_name, file_out)



if __name__=="__main__":

    parser = argparse.ArgumentParser(description=
    """Convert one module map file with Double_t branches to Float_t"""
    )
    parser.add_argument("inputFile",type=str,help="Input module map file to be converted")
    args = parser.parse_args()

    convert_to_float(args.inputFile)