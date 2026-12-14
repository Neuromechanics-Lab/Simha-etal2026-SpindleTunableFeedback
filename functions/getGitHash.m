function hash = getGitHash(repoDir)
% GETGITHASH Returns current git commit hash (short form)
%   Returns 'unknown' if not in a git repo or git unavailable
%
% Usage:
%   hash = getGitHash();          % track the repo where the caller lives
%   hash = getGitHash(repoDir);   % track a specific repo directory
%   results.git_hash = getGitHash();  % Save with your results for reproducibility
%
% Pass an explicit repoDir when the calling script does not itself live in a
% git repo (e.g. record the shared model repo that actually runs the sim).
%
% Example:
%   results.data = myData;
%   results.timestamp = datetime('now');
%   results.git_hash = getGitHash();
%   save('results.mat', 'results');
%
% Later, to reproduce results:
%   load('results.mat');
%   disp(results.git_hash);  % Shows which code version created this
%   % Use: git checkout <hash> to go back to that exact code version

    if nargin >= 1 && ~isempty(repoDir)
        % Track the explicitly requested repo directory
        callerDir = repoDir;
    else
        % Get the calling script's directory and run git from there
        % This tracks the repo where the simulation script lives, not this utility
        stack = dbstack('-completenames');
        if length(stack) > 1
            % Get the directory of the script that called this function
            callerDir = fileparts(stack(2).file);
        else
            % Fallback to current directory if called from command line
            callerDir = pwd;
        end
    end

    [status, hash] = system(sprintf('cd "%s" && git rev-parse --short HEAD', callerDir));
    if status == 0
        hash = strtrim(hash);
    else
        hash = 'unknown';
    end
end
