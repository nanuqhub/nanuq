#!/bin/bash

list_clean="`\find ./cfgs -name BLD`"

list_clean+=" `\find ./cfgs -name WORK`"

list_clean+=" `\find ./cfgs -name EXP00`"


case "$1" in

    "all")
        echo " => adding all \`MY_SRC\` to removal list..."
        list_clean+=" `\find ./cfgs -name MY_SRC`"
        ;;
    "generic")
        echo " => adding \`cfgs/generic/MY_SRC\` to removal list..."
        list_clean+=" ./cfgs/generic/MY_SRC"
        ;;
    "generic_cpl_oce")
        echo " => adding \`cfgs/generic_cpl_oce/MY_SRC\` to removal list..."
        list_clean+=" ./cfgs/generic_cpl_oce/MY_SRC"
        ;;
esac

echo
echo "  ===> will delete: ${list_clean} !!??"
sleep 2

rm -f *.log

rm -rf ${list_clean}

rm -f ./mk/full_key_list.txt

rm -f mk/arch.history mk/arch_nemo.fcm mk/cpp.fcm mk/cpp.history
