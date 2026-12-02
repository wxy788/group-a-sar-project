%SVA_SELFTEST MATLAB 版经典 SVA 自检 + 与 Python V0.1 的跨实现核对（脚本）
%
% 运行方式（本机命令行 matlab -batch 受 License Manager Error -5201 限制）：
%   1) 已打开的 GUI MATLAB 命令窗口：
%          cd('D:/study/SAR/src/sidelobe')
%          sva_selftest
%   2) 先在 GUI 执行 matlab.engine.shareEngine，再由项目脚本连接：
%          python src/sidelobe/run_sva_engine.py
%
% 检查项：
%   [1] wmax=0 恒等变换（SVA_2D 与 SVA_OVERSAMPLED 两条路径）
%   [2] alpha 逐点空变：范围 [0,0.5]、主瓣≈0、第一旁瓣≈0.5、守卫可关闭
%   [3] 离散剖面口径下 PSLR 显著改善且 -3 dB 主瓣宽度不变
%   [4] 与 Python 保存的复数结果逐点比对（跨语言一致性，最严格）
%   [5] mode='split'（SVNN 官方实虚分离）路径可运行且有效
%
% 结果同时打印到命令窗口，并写入
%   results/metrics/sidelobe_matlab_crosscheck.json
% （results/ 默认被 .gitignore 忽略；需要留档时再手工入库）
%
% 若 data/processed/sidelobe/v01_single.mat 不存在（全新 clone），检查 [4] 会跳过，
% 其余检查仍可独立运行；要生成该数据请先跑 python src/sidelobe/run_v01.py。

    here = fileparts(mfilename('fullpath'));
    if ~isempty(here)
        addpath(here);
    end
    root = fileparts(fileparts(here));
    tag = {'FAIL', 'PASS'};
    nFail = 0;
    res = struct();
    res.version = '0.1.0';
    res.implementation = 'MATLAB';
    res.matlab_version = version;
    res.timestamp = datestr(now, 'yyyy-mm-ddTHH:MM:SS');

    fprintf('\n=== MATLAB 经典 SVA 自检 / V0.1 跨实现核对 ===\n');
    fprintf('    MATLAB %s\n', version);

    N = 256; Q = 4;
    g = sva_point_target(N, Q);
    [~, pk] = max(abs(g(:)));
    [cr, cc] = ind2sub([N N], pk);

    % ---- [1] 恒等变换 ----
    y0 = sva_2d(g, 'tapStep', Q, 'wmax', 0);
    e1 = max(abs(y0(:) - g(:)));
    small = sva_point_target(64, 2);
    y0b = sva_oversampled(small, 'oversample', 2, 'wmax', 0, 'decimate', true);
    e1b = max(abs(y0b(:) - small(:)));
    ok1 = e1 < 1e-12 && e1b < 1e-10;
    nFail = nFail + ~ok1;
    fprintf('  [1] wmax=0 恒等          sva_2d %.3e / oversampled %.3e   %s\n', ...
        e1, e1b, tag{double(ok1)+1});
    res.identity_error_2d = e1;
    res.identity_error_oversampled = e1b;

    % ---- [2] alpha 空变特性 ----
    [y, ar, aa] = sva_2d(g, 'tapStep', Q);
    aPeak = max(ar(cr, cc), aa(cr, cc));
    aSide = aa(cr, cc + 2*Q);
    aMax = max([ar(:); aa(:)]);
    aMin = min([ar(:); aa(:)]);
    [~, arOff] = sva_2d(g, 'tapStep', Q, 'nullGuard', 0);
    aPeakOff = arOff(cr, cc);
    ok2 = aMin >= 0 && aMax <= 0.5 + 1e-12 && aPeak < 0.05 && ...
        aSide > 0.35 && abs(aPeakOff - 0.5) < 1e-6;
    nFail = nFail + ~ok2;
    fprintf('  [2] alpha 空变           峰值 %.3f / 旁瓣 %.3f / 范围 [%.3f,%.3f]   %s\n', ...
        aPeak, aSide, aMin, aMax, tag{double(ok2)+1});
    res.alpha_peak = aPeak;
    res.alpha_first_sidelobe = aSide;
    res.alpha_peak_no_guard = aPeakOff;

    % ---- [3] 指标（离散剖面，口径同 week3_imaging.m::analyze_1d）----
    mIn = sva_analyze_1d(abs(g(:, cc)));
    mOut = sva_analyze_1d(abs(y(:, cc)));
    gain = mIn.pslr_db - mOut.pslr_db;
    ratio = mOut.width_3db_samples / mIn.width_3db_samples;
    ok3 = gain >= 12 && abs(ratio - 1) <= 0.05 && isfinite(mOut.pslr_db);
    nFail = nFail + ~ok3;
    fprintf('  [3] PSLR %.2f -> %.2f dB (改善 %.2f), W3 %.3f -> %.3f (%.3fx)   %s\n', ...
        mIn.pslr_db, mOut.pslr_db, gain, mIn.width_3db_samples, ...
        mOut.width_3db_samples, ratio, tag{double(ok3)+1});
    res.pslr_input_db = mIn.pslr_db;
    res.pslr_sva_db = mOut.pslr_db;
    res.width_input_samples = mIn.width_3db_samples;
    res.width_sva_samples = mOut.width_3db_samples;

    % ---- [4] 与 Python V0.1 复数结果逐点比对 ----
    matPath = fullfile(root, 'data', 'processed', 'sidelobe', 'v01_single.mat');
    res.crosscheck_available = false;
    res.crosscheck_max_abs_error = -1;
    if exist(matPath, 'file') == 2
        d = load(matPath);
        pyIn = double(d.input);
        pySva = double(d.sva);
        ym = sva_2d(pyIn, 'tapStep', 4);
        e4 = max(abs(ym(:) - pySva(:)));
        rel4 = e4 / max(abs(pySva(:)));
        ok4 = e4 < 1e-6;
        nFail = nFail + ~ok4;
        res.crosscheck_available = true;
        res.crosscheck_max_abs_error = e4;
        res.crosscheck_rel_error = rel4;
        res.crosscheck_source = 'data/processed/sidelobe/v01_single.mat';
        fprintf('  [4] 跨实现复数比对       max|Δ| = %.3e (相对 %.3e)   %s\n', ...
            e4, rel4, tag{double(ok4)+1});
    else
        fprintf('  [4] 跨实现复数比对       [跳过] 未找到 v01_single.mat，先跑 python run_v01.py\n');
    end

    % ---- [5] SVNN 官方 split 模式 ----
    ys = sva_2d(g, 'tapStep', Q, 'mode', 'split');
    ms = sva_analyze_1d(abs(ys(:, cc)));
    ok5 = all(isfinite(ys(:))) && (mIn.pslr_db - ms.pslr_db) >= 10;
    nFail = nFail + ~ok5;
    fprintf('  [5] split 模式           PSLR %.2f dB   %s\n', ...
        ms.pslr_db, tag{double(ok5)+1});
    res.pslr_split_db = ms.pslr_db;

    % ---- 汇总 ----
    res.n_failed = nFail;
    res.all_ok = (nFail == 0);
    outDir = fullfile(root, 'results', 'metrics');
    if exist(outDir, 'dir') ~= 7
        mkdir(outDir);
    end
    outPath = fullfile(outDir, 'sidelobe_matlab_crosscheck.json');
    fid = fopen(outPath, 'w');
    if fid > 0
        fwrite(fid, jsonencode(res));
        fclose(fid);
        fprintf('    核对结果已写入 %s\n', outPath);
    end
    fprintf('=== 结果：%d 项失败 ===\n\n', nFail);
    assert(nFail == 0, 'sva_selftest: 存在未通过的检查项');
