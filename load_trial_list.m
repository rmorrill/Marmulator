function TL = load_trial_list(json_file)
% load_trial_list  Read and validate a Marmulator trial-list JSON file.
%
%   TL = load_trial_list('/path/to/trial_list.json')
%
% Used by engine.m when the param file sets trial_list_file (movie mode). Each
% condition names a movie, a fixation image and a background; engine.m builds the
% trial sequence from the conditions. Errors are raised here, before the session
% starts, for missing files, empty background folders and malformed entries.
%
% JSON format (plain JSON: no comments allowed):
%   {
%     "name": "headturn_ring6_v1",                 (optional, default: file name)
%     "root": "/home/ryan/Documents/Stimuli",       (optional; relative paths resolve
%                                                   against root, else the JSON's folder)
%     "defaults": {                                (optional; used by conditions that
%       "background": {"folder": "bgs", "pattern": "background_ring6_*.png"},  leave a
%       "fixation_image": "first_frame"             field out)
%     },
%     "conditions": [
%       {"id": "L30", "movie": "movies/turnL30.mov"},
%       {"id": "R30", "movie": "movies/turnR30.mov", "weight": 2,
%        "fixation_image": "fix/front.png", "background": {"file": "bgs/grey.png"}},
%       {"id": "R30_nobg", "movie": "movies/turnR30.mov", "background": null}
%     ]
%   }
%
%   movie           required. Path to the movie file.
%   image           reserved for images mode (one image per trial). Recognised but not
%                   supported yet: a condition using it is rejected with a clear error.
%   fixation_image  "first_frame" = frame 0 of the movie (extracted by engine.m at load),
%                   a path = that image, null or absent with no default = plain fixation dot.
%   background      {"file": path} | {"folder": path, "pattern": glob (default "*.png")}
%                   | null = none. A folder gives a pool; engine.m picks one per trial.
%   weight          positive integer, default 1: repeats per block of conditions.
%   id              optional label, default "cond<k>".
% Unrecognised fields are ignored.
%
% Output struct TL:
%   name, file, json_text, n_cond
%   cond_id{c}, cond_weight(c)
%   movie_files{m}  cond_movie(c)    unique movie paths; movie index per condition
%   fix_files{f}    cond_fix(c)      unique image paths; >0 file index, -1 first_frame, 0 none
%   bg_files{b}     cond_bg_pool{c}  unique background paths; allowed indices per condition

assert(exist(json_file, 'file') == 2, 'trial list file not found: %s', json_file);
json_text = fileread(json_file);
try
    J = jsondecode(json_text);
catch me
    error('trial list %s is not valid JSON (note: comments are not allowed):\n%s', json_file, me.message);
end
json_file = resolve_path(json_file, pwd);   % absolute, so relative paths inside resolve the same from any cwd
[json_dir, json_name] = fileparts(json_file);

% root folder for relative paths
root = json_dir;
if isfield(J, 'root') && ~isempty(J.root)
    root = resolve_path(J.root, json_dir);
    assert(exist(root, 'dir') == 7, 'trial list root folder not found: %s', root);
end

defaults = struct();
if isfield(J, 'defaults') && isstruct(J.defaults); defaults = J.defaults; end

assert(isfield(J, 'conditions') && ~isempty(J.conditions), 'trial list %s has no "conditions"', json_file);
conds = J.conditions;
if isstruct(conds); conds = num2cell(conds); end   % jsondecode: struct array if fields match, else cell

n_cond = numel(conds);
cond_id = cell(1, n_cond);
cond_weight = ones(1, n_cond);
movie_paths = cell(1, n_cond);
fix_spec = cell(1, n_cond);     % 'first_frame', a full path, or ''
bg_lists = cell(1, n_cond);     % cell of full paths per condition
movie_exts = {'.mov', '.mp4', '.avi', '.mkv', '.mpg', '.mpeg', '.m4v', '.webm'};

for c = 1:n_cond
    C = conds{c};
    if isfield(C, 'id') && ~isempty(C.id); cond_id{c} = char(C.id); else; cond_id{c} = sprintf('cond%d', c); end
    tag = sprintf('condition %d (%s)', c, cond_id{c});

    % stimulus: "movie" (supported) or "image" (reserved for images mode, not supported yet)
    has_movie = isfield(C, 'movie') && ~isempty(C.movie);
    has_image = isfield(C, 'image') && ~isempty(C.image);
    assert(~(has_movie && has_image), '%s: give "movie" or "image", not both', tag);
    assert(~has_image, '%s: "image" conditions are not supported yet (images mode); only "movie" works for now', tag);
    assert(has_movie, '%s: "movie" is required', tag);
    movie_paths{c} = resolve_path(C.movie, root);
    assert(exist(movie_paths{c}, 'file') == 2, '%s: movie not found: %s', tag, movie_paths{c});
    [~, ~, ext] = fileparts(movie_paths{c});
    assert(any(strcmpi(ext, movie_exts)), '%s: unsupported movie extension %s', tag, ext);

    % weight
    if isfield(C, 'weight') && ~isempty(C.weight)
        w = C.weight;
        assert(isnumeric(w) && isscalar(w) && w >= 1 && w == round(w), '%s: weight must be a positive integer', tag);
        cond_weight(c) = w;
    end

    % fixation image: condition value (null counts as "none"), else default, else none
    if isfield(C, 'fixation_image')
        fi = C.fixation_image;
    elseif isfield(defaults, 'fixation_image')
        fi = defaults.fixation_image;
    else
        fi = [];
    end
    if isempty(fi)
        fix_spec{c} = '';
    elseif strcmp(fi, 'first_frame')
        fix_spec{c} = 'first_frame';
    else
        fix_spec{c} = resolve_path(fi, root);
        assert(exist(fix_spec{c}, 'file') == 2, '%s: fixation image not found: %s', tag, fix_spec{c});
    end

    % background: condition value (null counts as "none"), else default, else none
    if isfield(C, 'background')
        bg = C.background;
    elseif isfield(defaults, 'background')
        bg = defaults.background;
    else
        bg = [];
    end
    bg_lists{c} = expand_background(bg, root, tag);
end

% unique files + per-condition indices
[movie_files, ~, cond_movie] = unique(movie_paths, 'stable');
cond_movie = cond_movie(:)';

is_file = ~cellfun(@isempty, fix_spec) & ~strcmp(fix_spec, 'first_frame');
fix_files = unique(fix_spec(is_file), 'stable');
cond_fix = zeros(1, n_cond);
cond_fix(strcmp(fix_spec, 'first_frame')) = -1;
for c = find(is_file)
    cond_fix(c) = find(strcmp(fix_files, fix_spec{c}));
end

bg_files = unique([bg_lists{:}], 'stable');
cond_bg_pool = cell(1, n_cond);
for c = 1:n_cond
    [~, cond_bg_pool{c}] = ismember(bg_lists{c}, bg_files);
end

TL = struct();
if isfield(J, 'name') && ~isempty(J.name); TL.name = char(J.name); else; TL.name = json_name; end
TL.file = json_file;
TL.json_text = json_text;
TL.n_cond = n_cond;
TL.cond_id = cond_id;
TL.cond_weight = cond_weight;
TL.movie_files = movie_files(:)';
TL.cond_movie = cond_movie;
TL.fix_files = fix_files(:)';
TL.cond_fix = cond_fix;
TL.bg_files = bg_files(:)';
TL.cond_bg_pool = cond_bg_pool;

fprintf('Trial list "%s": %d conditions, %d movies, %d fixation image files, %d backgrounds\n', ...
    TL.name, n_cond, numel(TL.movie_files), numel(TL.fix_files), numel(TL.bg_files));
end

%% ------------------------------------------------------------------------
function p = resolve_path(p, base)
% absolute paths are kept; relative paths are joined to base
p = char(p);
if startsWith(p, '~')
    p = [getenv('HOME') p(2:end)];
end
if ~(startsWith(p, '/') || startsWith(p, '\\') || ~isempty(regexp(p, '^[A-Za-z]:', 'once')))
    p = fullfile(base, p);
end
end

function files = expand_background(bg, root, tag)
% returns a cell row of full paths (empty = no background)
files = {};
if isempty(bg)
    return
end
assert(isstruct(bg), '%s: "background" must be an object like {"file": ...} or {"folder": ...}, or null', tag);
if isfield(bg, 'file') && ~isempty(bg.file)
    f = resolve_path(bg.file, root);
    assert(exist(f, 'file') == 2, '%s: background not found: %s', tag, f);
    files = {f};
elseif isfield(bg, 'folder') && ~isempty(bg.folder)
    folder = resolve_path(bg.folder, root);
    assert(exist(folder, 'dir') == 7, '%s: background folder not found: %s', tag, folder);
    pattern = '*.png';
    if isfield(bg, 'pattern') && ~isempty(bg.pattern); pattern = char(bg.pattern); end
    d = dir(fullfile(folder, pattern));
    d = d(~[d.isdir]);
    assert(~isempty(d), '%s: no files matching %s in background folder %s', tag, pattern, folder);
    files = sort(fullfile(folder, {d.name}));
else
    error('%s: "background" needs a "file" or a "folder"', tag);
end
end
