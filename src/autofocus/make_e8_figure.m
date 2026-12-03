%% make_e8_figure.m — 为周报补一张 E8 案例的四联对比图
% 复用 week3_autofocus.m 的 fig_case 口径：参考 / 散焦 / MEAF / PGA（对数幅度，统一显示范围）。
% 数据来自已生成的 af_case_E8.mat 与 autofocus_metrics.csv，不重跑自聚焦算法。

ROOT = fileparts(fileparts(fileparts(mfilename('fullpath'))));   % src/autofocus -> 仓库根
CASE_DIR = fullfile(ROOT, 'data/processed/autofocus/cases');
MET_CSV  = fullfile(ROOT, 'results/metrics/autofocus_metrics.csv');
OUT      = fullfile(ROOT, 'results/figures/autofocus_case_E8.png');

% 读 E8 指标行
fid = fopen(MET_CSV, 'r');
hdr = strsplit(fgetl(fid), ',');
row = [];
while ~feof(fid)
    ln = fgetl(fid);
    if isempty(ln); continue; end
    parts = strsplit(ln, ',');
    if strcmp(parts{1}, 'E8'); row = parts; break; end
end
fclose(fid);
if isempty(row); error('E8 行未找到'); end
R = struct();
for k = 1:numel(hdr)
    R.(hdr{k}) = row{k};
end

% 数值化 fig_case 需要的字段
R.nrmse_def  = str2double(R.nrmse_defocus);
R.nrmse_meaf = str2double(R.nrmse_meaf);
R.nrmse_pga  = str2double(R.nrmse_pga);
R.entropy_ref  = str2double(R.entropy_ref);
R.entropy_def  = str2double(R.entropy_defocus);
R.entropy_meaf = str2double(R.entropy_meaf);
R.entropy_pga  = str2double(R.entropy_pga);
R.id   = 'E8';
R.desc = R.desc;

% 调 week3_autofocus.m 内的 fig_case（同目录，MATLAB 可直接按文件内局部函数不可见，
% 故在此内联同款绘制逻辑）
S = load(fullfile(CASE_DIR, 'af_case_E8.mat'));
imgs = {S.ref, S.def, S.img_meaf, S.img_pga};
tits = {'reference (focused)', 'defocused input', 'MEAF corrected', 'PGA corrected'};
nrm  = [0, R.nrmse_def, R.nrmse_meaf, R.nrmse_pga];
ent  = [R.entropy_ref, R.entropy_def, R.entropy_meaf, R.entropy_pga];
db = cell(1,4); allv = [];
for k = 1:4
    a = abs(imgs{k}); a(a <= 0) = 1e-12;
    db{k} = 20 * log10(a / max(a(:)));
    allv = [allv; db{k}(:)]; %#ok<AGROW>
end
vmin = prctile_local(allv, 5); vmax = 0;
h = figure('Visible', 'off', 'Position', [100 100 1000 820]);
for k = 1:4
    subplot(2,2,k);
    imagesc(db{k}, [vmin vmax]); colormap('gray'); axis image;
    title(sprintf('%s\nNRMSE=%.4f  H=%.4f', tits{k}, nrm(k), ent(k)));
    if k >= 3; xlabel('azimuth (samples)'); end
    if mod(k,2) == 1; ylabel('range (samples)'); end
end
if ~isempty(which('sgtitle'))
    sgtitle(sprintf('%s  %s', R.id, R.desc), 'Interpreter', 'none');
end
print(OUT, '-dpng', '-r110');
close(h);
fprintf('已生成 %s\n', OUT);

function y = prctile_local(x, p)
    x = sort(x(:));
    if isempty(x); y = NaN; return; end
    idx = max(1, min(numel(x), round(p/100 * numel(x))));
    y = x(idx);
end
