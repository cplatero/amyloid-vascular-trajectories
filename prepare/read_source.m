function T = read_source(srcDir, file, matVar)
%READ_SOURCE  Read one source table, whatever its format.
%
%   T = read_source(srcDir, file)           .csv, .txt, .xlsx, .xls
%   T = read_source(srcDir, file, matVar)   .mat (variable matVar)
%
%   file may contain a wildcard ('ADNIMERGE*.csv'): the most recent match
%   (by name, so by LONI download date) is used. Text columns are read as
%   strings.
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

f = resolve(srcDir, file);
[~, ~, ext] = fileparts(f);
switch lower(ext)
    case '.mat'
        if nargin < 3 || isempty(matVar)
            S = load(f);
            fn = fieldnames(S);
            if numel(fn) ~= 1
                error('read_source:var', '%s holds several variables; give matVar.', f);
            end
            T = S.(fn{1});
        else
            S = load(f, matVar);
            if ~isfield(S, matVar)
                error('read_source:var', 'Variable %s not found in %s.', matVar, f);
            end
            T = S.(matVar);
        end
    case {'.csv', '.txt', '.xlsx', '.xls'}
        T = readtable(f, 'TextType', 'string', 'VariableNamingRule', 'preserve');
    otherwise
        error('read_source:format', 'Unknown format: %s', f);
end
if istable(T), n = height(T); else, n = size(T, 1); end
fprintf('[read] %s (%d rows)\n', f, n);
end


function f = resolve(srcDir, file)
if isempty(file)
    error('read_source:empty', 'Empty file name: complete prepare_config.m.');
end
if is_absolute(file), f = file; else, f = fullfile(srcDir, file); end
if any(f == '*')
    d = dir(f);
    if isempty(d), error('read_source:missing', 'No file matches %s', f); end
    names = sort({d.name});
    f = fullfile(d(1).folder, names{end});
elseif ~exist(f, 'file')
    error('read_source:missing', 'File not found: %s', f);
end
end


function tf = is_absolute(p)
p = char(p);
tf = ~isempty(p) && (p(1) == '/' || p(1) == '\' || (numel(p) > 1 && p(2) == ':'));
end
