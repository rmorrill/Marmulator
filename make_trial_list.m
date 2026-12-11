%% make_trial_list.m
% Generate a Marmulator trial-list JSON from a folder of movies.
%
%   - one condition per movie in movie_folder
%   - every trial draws its background at random from bg_folder (engine.m picks
%     one per trial, balanced across the pool for each movie)
%   - fixation image = each movie's first frame, unless you give separate images
%
% Edit the SETTINGS block and run. The JSON is written to out_file, then checked
% with load_trial_list (the same loader engine.m uses), so a file that passes here
% will load in a session. Point a params file at it with
%   trial_list_file = '<out_file>';

clear

%% ===== SETTINGS =========================================================

% Movies: one condition per file matching movie_pattern
movie_folder  = '/home/ryan/Documents/Stimuli/marmohead3d_head_turn_trial_list/videos/';
movie_pattern = '*.mov';

% Backgrounds: random draw from this folder on every trial ('' = no background)
bg_folder  = '/home/ryan/Documents/Stimuli/marmohead3d_head_turn_trial_list/ring6_bgs/';
bg_pattern = 'bg_*.png';

% Fixation image, one of:
%   'first_frame'      frame 0 of each movie (recommended: seamless handoff)
%   a file path        that one image on every trial
%   a folder path      a separate image per movie, matched by name:
%                      <movie name><fix_suffix>.png/.jpg/.tif (e.g. turnL30.mov -> turnL30.png)
fix_source  = 'first_frame';
fix_suffix  = '';            % folder mode: e.g. '_fix' to match turnL30_fix.png
fix_missing = 'error';       % folder mode, no match found: 'error' | 'first_frame'

% Per-movie exceptions (optional). Movie name without extension, then a value.
%   fix_overrides: 'first_frame', an image path, or '' for no image (plain dot)
%   bg_overrides:  an image path, a folder path (random pool, bg_pattern), or '' for none
%   weights:       repeats per block (default 1)
fix_overrides = { % 'Ash_turnL45_alpha_qtrle', '/path/to/front_face.png'
                };
bg_overrides  = { % 'Ash_TURN_30_opaque_qtrle', ''
                };
weights       = { % 'Ash_turnR45_alpha_qtrle', 2
                };

% Output
out_name = 'trial_list_v121126.json'; 
%out_file  = fullfile(movie_folder, 'trial_list.json');
out_file = fullfile('/home/ryan/Documents/Stimuli/marmohead3d_head_turn_trial_list/', out_name); 
list_name = '';              % '' = output file name; saved with each session

check_movies = true;         % ffprobe every movie: codec, transparency, size, frame rate

%% ===== BUILD =============================================================

movie_folder = abs_path(movie_folder);
assert(exist(movie_folder, 'dir') == 7, 'movie_folder not found: %s', movie_folder);
d = dir(fullfile(movie_folder, movie_pattern));
d = d(~[d.isdir]);
assert(~isempty(d), 'no files matching %s in %s', movie_pattern, movie_folder);
movie_files = sort(fullfile(movie_folder, {d.name}));
n_mov = numel(movie_files);
movie_names = cell(1, n_mov);
for m = 1:n_mov
    [~, movie_names{m}] = fileparts(movie_files{m});
end

if isempty(fix_overrides); fix_overrides = cell(0, 2); end
if isempty(bg_overrides);  bg_overrides  = cell(0, 2); end
if isempty(weights);       weights       = cell(0, 2); end
check_override_names(fix_overrides, movie_names, 'fix_overrides');
check_override_names(bg_overrides,  movie_names, 'bg_overrides');
check_override_names(weights,       movie_names, 'weights');

% fixation: what kind of source?
fix_kind = 'first_frame';
if ~strcmp(fix_source, 'first_frame')
    fix_source = abs_path(fix_source);
    if exist(fix_source, 'dir') == 7
        fix_kind = 'folder';
    elseif exist(fix_source, 'file') == 2
        fix_kind = 'file';
    else
        error('fix_source is not ''first_frame'', an existing file or an existing folder: %s', fix_source);
    end
end

% backgrounds
has_bg = ~isempty(bg_folder);
if has_bg
    bg_folder = abs_path(bg_folder);
    assert(exist(bg_folder, 'dir') == 7, 'bg_folder not found: %s', bg_folder);
    bgd = dir(fullfile(bg_folder, bg_pattern));
    assert(~isempty(bgd), 'no files matching %s in %s', bg_pattern, bg_folder);
end

J = struct();
if isempty(list_name); [~, list_name] = fileparts(out_file); end
J.name = list_name;
J.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
J.generated_by = 'make_trial_list.m';
J.defaults = struct();
if has_bg
    J.defaults.background = struct('folder', bg_folder, 'pattern', bg_pattern);
end
switch fix_kind
    case 'first_frame'; J.defaults.fixation_image = 'first_frame';
    case 'file';        J.defaults.fixation_image = fix_source;
end

NULL = '__json_null__';   % written as JSON null ("none")
img_exts = {'.png', '.jpg', '.jpeg', '.tif', '.tiff', '.bmp'};
conds = cell(1, n_mov);
missing = {};
for m = 1:n_mov
    C = struct('id', movie_names{m}, 'movie', movie_files{m});

    % fixation image
    if strcmp(fix_kind, 'folder')
        f = find_matching_image(fix_source, [movie_names{m} fix_suffix], img_exts);
        if ~isempty(f)
            C.fixation_image = f;
        elseif strcmp(fix_missing, 'first_frame')
            C.fixation_image = 'first_frame';
        else
            missing{end+1} = [movie_names{m} fix_suffix]; %#ok<SAGROW>
        end
    end
    k = find(strcmp(fix_overrides(:,1)', movie_names{m}));
    if ~isempty(k)
        v = fix_overrides{k(end), 2};
        if isempty(v)
            C.fixation_image = NULL;   % plain fixation dot
        elseif strcmp(v, 'first_frame')
            C.fixation_image = 'first_frame';
        else
            C.fixation_image = abs_path(v);
        end
    end

    % background override
    k = find(strcmp(bg_overrides(:,1)', movie_names{m}));
    if ~isempty(k)
        v = bg_overrides{k(end), 2};
        if isempty(v)
            C.background = NULL;       % no background
        elseif exist(abs_path(v), 'dir') == 7
            C.background = struct('folder', abs_path(v), 'pattern', bg_pattern);
        else
            C.background = struct('file', abs_path(v));
        end
    end

    % weight
    k = find(strcmp(weights(:,1)', movie_names{m}));
    if ~isempty(k); C.weight = weights{k(end), 2}; end

    conds{m} = C;
end
if ~isempty(missing)
    error(['No fixation image in %s for:\n  %s\n(looked for %s; set fix_missing = ''first_frame'' ' ...
        'to fall back to the movie''s first frame)'], fix_source, strjoin(missing, '\n  '), strjoin(img_exts, ' '));
end
J.conditions = conds;

%% ===== WRITE =============================================================

json_text = jsonencode(J, 'PrettyPrint', true);
json_text = strrep(json_text, ['"' NULL '"'], 'null');
if exist(out_file, 'file') == 2; fprintf('Overwriting %s\n', out_file); end
fid = fopen(out_file, 'w');
assert(fid > 0, 'cannot write %s', out_file);
fwrite(fid, json_text, 'char');
fclose(fid);
fprintf('Wrote %s\n', out_file);

%% ===== CHECK =============================================================

% the same loader engine.m uses: errors here would stop a session
TL = load_trial_list(out_file);

fprintf('\n%-36s %-6s %-40s %s\n', 'condition', 'weight', 'fixation image', 'background');
for c = 1:TL.n_cond
    switch sign(TL.cond_fix(c))
        case -1; fx = 'first frame';
        case  0; fx = '(none: dot)';
        case  1; [~, fn, fe] = fileparts(TL.fix_files{TL.cond_fix(c)}); fx = [fn fe];
    end
    nb = numel(TL.cond_bg_pool{c});
    if nb == 0; bx = '(none)';
    elseif nb == 1; [~, fn, fe] = fileparts(TL.bg_files{TL.cond_bg_pool{c}}); bx = [fn fe];
    else; bx = sprintf('random from %d', nb);
    end
    fprintf('%-36s %-6d %-40s %s\n', TL.cond_id{c}, TL.cond_weight(c), fx, bx);
end

if check_movies
    fprintf('\nMovie check (ffprobe):\n');
    sizes = {};
    for m = 1:numel(TL.movie_files)
        info = probe_movie(TL.movie_files{m});
        [~, fn, fe] = fileparts(TL.movie_files{m});
        if isempty(info)
            fprintf('  %-40s ffprobe failed, not checked\n', [fn fe]);
            continue
        end
        fprintf('  %-40s %s %s %sx%s %s fps, %s frames\n', [fn fe], info.codec_name, info.pix_fmt, ...
            info.width, info.height, info.r_frame_rate, info.nb_frames);
        sizes{end+1} = [info.width 'x' info.height]; %#ok<SAGROW>
        conds_m = find(TL.cond_movie == m);
        uses_bg = any(cellfun(@numel, TL.cond_bg_pool(conds_m)) > 0);
        if ~strcmp(info.codec_name, 'qtrle')
            warning('%s is %s, not qtrle: first-frame stall may cost frames (see QTRLE_EXPORT_GUIDE.md)', [fn fe], info.codec_name);
        end
        if uses_bg && ~contains(info.pix_fmt, 'a')
            warning('%s has no alpha channel (%s): the background will be completely hidden behind it', [fn fe], info.pix_fmt);
        end
    end
    if numel(unique(sizes)) > 1
        warning('movies have different sizes: %s', strjoin(unique(sizes), ', '));
    end
end

fprintf('\nIn your params file:\n  trial_list_file = ''%s'';\n', out_file);

%% ===== HELPERS ===========================================================

function p = abs_path(p)
p = char(p);
if startsWith(p, '~'); p = [getenv('HOME') p(2:end)]; end
if ~startsWith(p, '/') && isempty(regexp(p, '^[A-Za-z]:', 'once'))
    p = fullfile(pwd, p);
end
end

function check_override_names(ov, movie_names, label)
if isempty(ov); return; end
assert(size(ov, 2) == 2, '%s must be a two-column cell: {movie name, value; ...}', label);
bad = setdiff(ov(:,1)', movie_names);
assert(isempty(bad), '%s names movies that are not in movie_folder: %s', label, strjoin(bad, ', '));
end

function f = find_matching_image(folder, base, exts)
f = '';
for e = exts
    cand = fullfile(folder, [base e{1}]);
    if exist(cand, 'file') == 2; f = cand; return; end
    cand = fullfile(folder, [base upper(e{1})]);
    if exist(cand, 'file') == 2; f = cand; return; end
end
end

function info = probe_movie(f)
% codec, pixel format, size, frame rate and frame count; [] if ffprobe fails
info = [];
cmd = sprintf(['LD_LIBRARY_PATH= ffprobe -v error -select_streams v:0 ' ...
    '-show_entries stream=codec_name,pix_fmt,width,height,r_frame_rate,nb_frames ' ...
    '-of default=noprint_wrappers=1 "%s"'], f);
[status, out] = system(cmd);
if status ~= 0; return; end
info = struct('codec_name', '?', 'pix_fmt', '?', 'width', '?', 'height', '?', 'r_frame_rate', '?', 'nb_frames', '?');
lines = strsplit(strtrim(out), newline);
for k = 1:numel(lines)
    kv = strsplit(lines{k}, '=');
    if numel(kv) == 2 && isfield(info, kv{1}); info.(kv{1}) = strtrim(kv{2}); end
end
end
