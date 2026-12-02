function res = sva_analyze_1d(prof)
%SVA_ANALYZE_1D 单条幅度剖面的 PSLR / ISLR / -3 dB 主瓣宽度。
%
%   口径逐行取自 src/imaging/week3_imaging.m::analyze_1d（本项目统一指标），
%   字段名也保持一致，方便 MATLAB 侧与成像基线直接对照：
%       res.pslr_db, res.islr_db, res.width_3db_samples,
%       res.peak_idx, res.peak_amp, res.mainlobe
%
%   主瓣边界 = 峰值两侧第一个局部极小（第一零点）；
%   PSLR = 10log10(最大旁瓣功率 / 主瓣峰值功率)；
%   ISLR = 10log10(旁瓣积分功率 / 主瓣积分功率)；
%   -3 dB 宽度用幅度降到 peak/sqrt(2) 的两点做线性插值。
%
%   **注意口径差异**：本函数吃的是离散剖面；V0.1 对照表用的是
%   Python metrics.py 的 16× 带限 sinc 插值口径。因此这里只用于 MATLAB
%   侧快速自检，严格的跨实现核对请比较复数数组（见 SVA_SELFTEST 检查 4）。
%
%   See also SVA_SELFTEST, SVA_2D.

    prof = double(prof(:));
    prof(prof < 0) = 0;
    n = numel(prof);
    pk = find(prof == max(prof), 1);
    peak = prof(pk);
    if peak <= 0
        res = struct('pslr_db', NaN, 'islr_db', NaN, ...
            'width_3db_samples', NaN, 'peak_idx', pk, 'peak_amp', 0.0, ...
            'mainlobe', [pk pk]);
        return;
    end

    [left, right] = sva_find_nulls(prof, pk);
    mainlobe_pow = sum(prof(left:right).^2);
    side_mask = true(n, 1);
    side_mask(left:right) = false;
    side = prof(side_mask);
    side = side(side > 0);
    if isempty(side)
        max_sidelobe = 0;
    else
        max_sidelobe = max(side);
    end
    sidelobe_pow = sum(side.^2);
    res.pslr_db = 10 * log10(max_sidelobe^2 / peak^2);
    res.islr_db = 10 * log10(sidelobe_pow / mainlobe_pow);

    half = peak / sqrt(2);
    i = pk;
    while i > 1 && prof(i) > half
        i = i - 1;
    end
    if prof(i) <= 0
        left3 = i;
    else
        left3 = i + (half - prof(i)) / (prof(i+1) - prof(i));
    end
    i = pk;
    while i < n && prof(i) > half
        i = i + 1;
    end
    if i >= n
        right3 = n;
    else
        right3 = i + (half - prof(i)) / (prof(i+1) - prof(i));
    end
    res.width_3db_samples = right3 - left3;
    res.peak_idx = pk;
    res.peak_amp = peak;
    res.mainlobe = [left, right];
end

function [left, right] = sva_find_nulls(prof, pk)
    n = numel(prof);
    i = pk;
    while i > 1 && prof(i-1) <= prof(i)
        i = i - 1;
    end
    left = i;
    i = pk;
    while i < n && prof(i+1) <= prof(i)
        i = i + 1;
    end
    right = i;
end
