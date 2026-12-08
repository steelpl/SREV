function vis = figure_visibility()
%FIGURE_VISIBILITY 'on' in an interactive session, 'off' when headless.
%
%   Figures are shown in desktop MATLAB and MATLAB Online, and hidden in
%   'matlab -batch' runs and in Octave without a GUI. The examples save
%   every figure to examples/output either way.

vis = 'on';
if exist('OCTAVE_VERSION', 'builtin')
    if ~isguirunning()
        vis = 'off';
    end
elseif exist('batchStartupOptionUsed', 'builtin') || exist('batchStartupOptionUsed', 'file')
    if batchStartupOptionUsed
        vis = 'off';
    end
end
end
