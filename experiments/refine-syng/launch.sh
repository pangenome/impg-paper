#!/usr/bin/env bash
# launch.sh <name> <command...>: runs the command in the background, log in logs/<name>.log, exit code in logs/<name>.done
name=$1; shift
rm -f logs/$name.done
setsid bash -c "\"\$@\" > logs/$name.log 2>&1; echo \$? > logs/$name.done" _ "$@" < /dev/null > /dev/null 2>&1 &
echo "launched $name pid $!"
