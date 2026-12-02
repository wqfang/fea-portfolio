@echo off
rem Cover-glass drop, Abaqus/Explicit, SC8R glass (Learning Edition: < 1,000 nodes)
call abaqus job=exp_drop10cm_SC8R interactive
call abaqus python extract_cover_glass.py exp_drop10cm_SC8R.odb
call abaqus job=exp_drop30cm_SC8R interactive
call abaqus python extract_cover_glass.py exp_drop30cm_SC8R.odb
call abaqus job=exp_drop50cm_SC8R interactive
call abaqus python extract_cover_glass.py exp_drop50cm_SC8R.odb
