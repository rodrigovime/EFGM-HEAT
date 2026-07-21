function run_all_heat_transfer_examples(varargin)
%RUN_ALL_HEAT_TRANSFER_EXAMPLES Run every repository example.
% By default this also runs the moving heat-source case, which is the most
% expensive example. To skip it during a quick documentation/test pass, use:
%
%   run_all_heat_transfer_examples('IncludeMovingSource',false)

parser = inputParser;
parser.addParameter('IncludeMovingSource', true, @(value)islogical(value) && isscalar(value));
parser.parse(varargin{:});

repoDir = fileparts(mfilename('fullpath'));
addpath(genpath(repoDir));

examples = { ...
    'heat_transfer_1d_linear', ...
    'heat_transfer_1d_nonlinear', ...
    'heat_transfer_2d_linear', ...
    'heat_transfer_2d_nonlinear', ...
    'heat_transfer_3d_linear', ...
    'heat_transfer_3d_nonlinear', ...
    'heat_transfer_axisymmetric'};

if parser.Results.IncludeMovingSource
    examples{end+1} = 'heat_transfer_moving_source';
end

startDir = pwd;
cleanup = onCleanup(@()cd(startDir));
cd(repoDir);

fprintf('Running %d HeatTransfer examples from:\n  %s\n\n', numel(examples), repoDir);
for iExample = 1:numel(examples)
    exampleName = examples{iExample};
    fprintf('============================================================\n');
    fprintf('%s\n', exampleName);
    fprintf('============================================================\n');
    feval(exampleName);
    fprintf('\n');
end

fprintf('All requested HeatTransfer examples completed.\n');

end
