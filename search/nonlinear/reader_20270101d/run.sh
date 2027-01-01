#!/bin/bash
# -I drops the script dir from sys.path; add only our own folder
python3 -I -B -c "import sys,runpy; sys.path.insert(0,'/home/claude/readers0101/H/work'); sys.argv=sys.argv[1:]; runpy.run_path(sys.argv[0],run_name='__main__')" "$@"
