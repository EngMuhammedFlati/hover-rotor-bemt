%RUN_ALL  Run verification, validation and the parametric study.
%   Run from the repository folder:  run_all
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src'), fullfile(here, 'tests'), fullfile(here, 'validation'), fullfile(here, 'studies'));
verify_all;
validate_knight_hefner;
chapter4_redo;
fprintf('\nDone. Results are in %s\n', fullfile(here, 'results'));
