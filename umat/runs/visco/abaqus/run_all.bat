@echo off
call abaqus job=shear_builtin interactive
call abaqus job=rotation_builtin interactive
call abaqus job=uniaxial_builtin interactive
