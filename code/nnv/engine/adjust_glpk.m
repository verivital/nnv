function adjust_glpk()
    % ADJUST_GLPK - Fix glpkmex for compatibility with NNV
    %
    % This function modifies the glpk.m file to comment out a problematic
    % 'clear glpkcc' statement that can cause issues during reachability
    % analysis.
    %
    % Platform-aware: Works on Windows (win64), Linux (glnxa64), and
    % macOS (maci64/maca64).
    %
    % Usage:
    %   adjust_glpk()
    %
    % Note: This is typically called automatically by install.m

    try
        % Locate glpk.m: tbxmanager v2 layout, then v1 layout, then the MATLAB path.
        arch = computer('arch');  % 'glnxa64', 'win64', 'maci64', or 'maca64'
        tbx_home = getenv('TBXMANAGER_HOME');
        candidates = {};
        if ~isempty(tbx_home)
            candidates{end+1} = fullfile(tbx_home, 'packages', 'glpkmex', '1.0', 'glpk.m');
        end
        candidates{end+1} = fullfile(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'tbxmanager'), 'toolboxes', 'glpkmex', '1.0', arch, ...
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
