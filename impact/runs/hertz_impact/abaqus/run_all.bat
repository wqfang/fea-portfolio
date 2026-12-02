@echo off
rem Hertz impact decks under the Learning Edition node cap
rem std_*: Abaqus/Standard implicit dynamics; exp_*: Abaqus/Explicit (then extract_odb.py)
call abaqus job=std_v1_b4_CAX8_n1_s200 interactive
call abaqus job=std_v1_b4_CAX4_n1_s200 interactive
call abaqus job=exp_v1_b4_CAX4R_n1_s200 interactive
call abaqus python extract_odb.py exp_v1_b4_CAX4R_n1_s200.odb
call abaqus job=std_v1_b4_CAX4_n2_s200 interactive
call abaqus job=exp_v1_b4_CAX4R_n2_s200 interactive
call abaqus python extract_odb.py exp_v1_b4_CAX4R_n2_s200.odb
