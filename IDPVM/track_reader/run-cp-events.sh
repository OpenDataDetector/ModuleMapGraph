n=7
mkdir /sps/atlas.new/c/collard/ModuleMapGraph/OUTPUT_DIR_TRACKS_WARREN_$n
mkdir /sps/atlas.new/c/collard/ModuleMapGraph/OUTPUT_DIR_TRACKS_WARREN_$n/valset_tracks
dir=$(pwd)
cp -R /scratch_ssd/collard/OUTPUT_DIR_TRACKS_WARREN_$n/valset_tracks/* /sps/atlas.new/c/collard/ModuleMapGraph/OUTPUT_DIR_TRACKS_WARREN_$n/valset_tracks/
#cd /scratch_ssd/collard/OUTPUT_DIR_TRACKS_WARREN_$n/valset_tracks/
#for f in *; do cp "/scratch_ssd/collard/OUTPUT_DIR_TRACKS_WARREN_$n/valset_tracks/$f" "/sps/atlas.new/c/collard/ModuleMapGraph/OUTPUT_DIR_TRACKS_WARREN_$n/valset_tracks/track_350200_$f"; done
 cd $dir