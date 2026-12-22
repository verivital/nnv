fprintf('\nINSTALLING NNV....');
fprintf('\nInstalling tbxmanager (requires MATLAB R2023a or later) ...');
tbxmanager_folder = 'tbxmanager';

root_folder = pwd();

list = dir;
if ~isfolder(tbxmanager_folder)
    mkdir(tbxmanager_folder);
end

% Keep the toolboxes inside NNV (code/nnv/tbxmanager), as with tbxmanager v1.
% tbxmanager v2 otherwise installs into ~/.tbxmanager. startup_nnv sets the
% same variable in later sessions. A user-provided TBXMANAGER_HOME is respected.
if isempty(getenv('TBXMANAGER_HOME'))
    setenv('TBXMANAGER_HOME', fullfile(root_folder, tbxmanager_folder));
end

% install mpt toobox and other dependencies
% tbxmanager v2 is required: the v1 client's package index points at the
% people.ee.ethz.ch file pool, which was removed in 2026 (see issue #463).
% Prefer the verivital fork; fall back to upstream if the fork still serves v1.
cd(tbxmanager_folder);
tbx_urls = {'https://raw.githubusercontent.com/verivital/tbxmanager/master/tbxmanager.m', ...
            'https://marekwadinger.github.io/tbxmanager/tbxmanager.m'};
for tbx_i = 1:numel(tbx_urls)
    try
        websave('tbxmanager.m', tbx_urls{tbx_i});
        if contains(fileread('tbxmanager.m'), 'tbx_baseDir')   % v2 client marker
            break;
        end
        fprintf('\n%s serves tbxmanager v1; trying the next source.', tbx_urls{tbx_i});
    catch tbx_err
        fprintf('\nCould not download %s (%s).', tbx_urls{tbx_i}, tbx_err.message);
    end
end
addpath(pwd);   % v2 does not add itself to the path when called without arguments
savepath
fprintf('\nInstalling tbxmanager toolbox is done!');

cd(root_folder);

fprintf('\nInstalling mpt toolbox and other dependencies...\n');
tbxmanager install mpt mptdoc;
tbxmanager install lcp hysdel cddmex clpmex glpkmex fourier sedumi;
% tbxmanager install yalmip; % todo: error due to license, need to force acceptance
fprintf('\nInstalling dependencies is done!');
adjust_glpk;

startup_nnv; % adding dependencies and nnv to the path

%% Post-Install Verification
fprintf('\n--- Verifying Installation ---\n');
install_ok = true;

% Test 1: Check Star class exists
if exist('Star', 'class') == 8
    fprintf('[OK] Star class available\n');
else
    fprintf('[FAIL] Star class not found\n');
    install_ok = false;
end

% Test 2: Create a simple Star set
try
    S = Star([0;0], [1;1]);
    fprintf('[OK] Star set creation works\n');
catch
    fprintf('[FAIL] Star set creation failed\n');
    install_ok = false;
end

% Test 3: Check NN class exists
if exist('NN', 'class') == 8
    fprintf('[OK] NN class available\n');
else
    fprintf('[FAIL] NN class not found\n');
    install_ok = false;
end

% Test 4: Check a layer works
try
    W = eye(2);
    b = [0; 0];
    layer = FullyConnectedLayer(W, b);
    out = layer.evaluate([1; 2]);
    fprintf('[OK] FullyConnectedLayer works\n');
catch
    fprintf('[FAIL] FullyConnectedLayer failed\n');
    install_ok = false;
end

fprintf('--- End Verification ---\n\n');

if install_ok
    fprintf('Installation SUCCESSFUL!\n');
else
    fprintf('Installation completed with WARNINGS - some features may not work.\n');
    fprintf('Run check_nnv_setup() for detailed diagnostics.\n');
end

fprintf('\nPlease go to examples or test folders to run case studies and test examples.');
fprintf('\nTHANK YOU FOR TRYING NNV!\n');
fprintf('For issues or suggestions, visit: github.com/verivital/nnv/issues\n\n');

% show toolboxes
ver()

function adjust_glpk()
    % Comment out glpk.m's 'clear glpkcc' (it breaks repeated LP calls in reach).
    try
        % Locate glpk.m: tbxmanager v2 layout, then v1 layout, then the MATLAB path.
        arch = computer('arch');  % 'glnxa64', 'win64', 'maci64', or 'maca64'
        tbx_home = getenv('TBXMANAGER_HOME');
        candidates = {};
        if ~isempty(tbx_home)
            candidates{end+1} = fullfile(tbx_home, 'packages', 'glpkmex', '1.0', 'glpk.m');
        end
        candidates{end+1} = fullfile('tbxmanager', 'toolboxes', 'glpkmex', '1.0', arch, ...
            sprintf('glpkmex_1_0_%s', arch), 'glpk.m');
        candidates{end+1} = which('glpk');
        filename = '';
        for k = 1:numel(candidates)
            if ~isempty(candidates{k}) && isfile(candidates{k})
                filename = candidates{k};
                break;
            end
        end
        if isempty(filename)
            fprintf('Note: glpkmex not found for platform %s (may not be needed)\n', arch);
            return;
        end

        % Comment out 'clear glpkcc;' by matching the line, not a fixed line number.
        lines = splitlines(string(fileread(filename)));
        hit = ~cellfun(@isempty, regexp(cellstr(lines), '^\s*clear\s+glpkcc\s*;?\s*$', 'once'));
        if ~any(hit)
            return;  % already adjusted, or a glpk.m without the statement
        end
        lines(hit) = "%clear glpkcc;";
        fid = fopen(filename, 'w');
        if fid == -1
            fprintf('Warning: Could not write to %s\n', filename);
            return;
        end
        fprintf(fid, '%s\n', lines(1:end-1));
        if strlength(lines(end)) > 0
            fprintf(fid, '%s\n', lines(end));
        end
        fclose(fid);
        fprintf('Adjusted glpk.m (%s)\n', filename);
    catch ME
        fprintf('Warning: Could not adjust glpk.m: %s\n', ME.message);
    end
end
