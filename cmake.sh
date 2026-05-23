build="./build"
if test $build; then
    rm -rf $build
fi
clear
cmake -B build