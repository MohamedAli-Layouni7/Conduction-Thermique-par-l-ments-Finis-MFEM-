bin_dir="bin"
build="build"
echo "Working directory $(pwd)"
dir_name=$(basename $(pwd))
clear;
make -C $build/  && ls $build/$dir_name/$bin_dir && $build/$dir_name/$bin_dir/$dir_name --mesh ./cube.mesh  -r 3 -o 2