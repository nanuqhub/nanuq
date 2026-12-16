#!/usr/bin/env bash

export VERSION_OMP="5.1"; # ROCm!
#export VERSION_OMP="4.x"; # Nvidia...
#export VERSION_OMP="cray"; # CRAY ou ROCm 7.1.1 sur Adastra!


script="./tests/bash/convert_src_to_OpenMP.sh"

if [ ! -f ${script} ]; then
    echo; echo "We need script: ${script} !!!"; echo; exit
fi

echo

list_cfgs=$( \ls cfgs/ 2>/dev/null )

if [ "${2}" = "" ]; then
    echo "USAGE: ./$( basename $0 )  <CFG>  <nb. of cores in // to use>"
    echo
    echo "     => with <CFG> chosen among:"
    for cc in ${list_cfgs}; do echo "        - ${cc}"; done
    echo
    exit
fi

CFG="${1}"
export NP_PAR="${2}"

echo ; echo " *  Going for ${CFG} on ${NP_PAR} cores in parallel!" ; echo


TARGET_DIR="cfgs/${CFG}/MY_SRC"

if [ -d ${TARGET_DIR} ]; then
    ca=$( \ls ${TARGET_DIR}/*90 2>/dev/null )
    if [ "${ca}" != "" ]; then
        echo
        echo " ${TARGET_DIR}/ is not empty! Doing nothing!!"
        echo
        exit
    fi
    rm -rf ${TARGET_DIR}/*
else
    mkdir -p ${TARGET_DIR}
fi

echo
echo " *** Will convert from OpenACC to OpenMP version ${VERSION_OMP} ***"
echo
sleep 2


# normal files:
${script}  ./src            ./${TARGET_DIR}

wait

echo
echo " *** OpenMP-converted sources saved into: ${TARGET_DIR}/"
echo



## files patched for OMP:
#${script}  ./tests/src_omp  ./${TARGET_DIR}
#wait
