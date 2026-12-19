%% =========================================================================
%  RUN ALL - Recursive method for a periodic serpentine spring (Group 20)
%  Runs every file of the project in task order and saves the whole
%  Command Window output in run_all_log.txt.
%  Keep the folder 'abaqus_files' (and 'functions') next to this file.
%  Run time: about 2-3 minutes (step 4 measures the computation time).
%
%  Note: each file starts with 'clear; clc; close all', so this launcher uses
%  no variables between the runs, and only the figures of the last file stay open.
%  To see the figures of one file, run that file on its own.
%  =========================================================================
cd(fileparts(mfilename('fullpath')));                 % work in the folder of this file
if exist('run_all_log.txt', 'file'), delete('run_all_log.txt'); end
diary('run_all_log.txt');   diary on

disp('######## 1/5  FULL FE MODEL, N = 1, 2, 4 + STIFFNESS MATRIX vs ABAQUS (tasks 2, 3, 7) ########');
run('FEM_displacements_N1_N2_N4.m');

disp('######## 2/5  CELL MATRIX AND SINGLE CELL vs ABAQUS AT EVERY NODE (tasks 2, 3) ########');
run('step1_cell_matrix_and_single_cell.m');

disp('######## 3/5  CONDENSATION TO THE EDGE DOFs (task 4) ########');
run('step2_condensation.m');

disp('######## 4/5  MERGING CELLS AND RECURSION TO THE ENTIRE DOMAIN (tasks 5, 7) ########');
run('step3_merging_and_recursion.m');

disp('######## 5/5  COMPUTATION TIME (task 8) ########');
run('step4_timing.m');

diary off
disp('Done. The full output is saved in run_all_log.txt');
