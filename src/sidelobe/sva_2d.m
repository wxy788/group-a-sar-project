function [y, alphaRange, alphaAzimuth] = sva_2d(img, varargin)
%SVA_2D 二维经典 SVA：先距离向（第 1 维）再方位向（第 2 维）可分离执行。
%
%   Y = SVA_2D(IMG)                        L = 1
%   Y = SVA_2D(IMG, 'tapStep', 4)          Q=4 过采样图像的常规用法
%   Y = SVA_2D(IMG, 'tapStep', [4 4])      分别指定 [L_range, L_azimuth]
%   [Y, AR, AA] = SVA_2D(...)              额外返回两遍的逐点 alpha 图
%
%   坐标约定：rows = 距离向(range)，cols = 方位向(azimuth)，与 Python 版一致。
%   输出为复数 double；AR/AA 为实数 double，取值 [0, wmax]。
%
%   Name-Value（默认值与 Python sva.py::sva_2d 完全一致）：
%     'tapStep'    1       标量或 [Lr, La]，正整数
%     'wmax'       0.5     alpha 上界；0 为恒等变换
%     'mode'       'complex' | 'split'
%     'boundary'   'edge'  | 'zero'
%     'nullGuard'  0.05    分母守卫相对门限
%
%   注意：方位向使用**非共轭转置**（.'），否则复数相位会被共轭、结果错误。
%   与 Python sva.py::_sva_axis(img, 0/1, ...) 逐行等价。
%
%   示例（第 8 周 Streamlit / MATLAB Engine 调用入口）：
%       out = sva_2d(slc_complex, 'tapStep', 4);
%       [out, ar, aa] = sva_2d(slc_complex, 'tapStep', 4);
%
%   See also SVA_1D, SVA_OVERSAMPLED, SVA_AXIS, SVA_SELFTEST.

    if ~ismatrix(img) || isempty(img)
        error('sva_2d:input', 'sva_2d 需要非空二维复数图像');
    end

    p = inputParser;
    okStep = @(v) isnumeric(v) && numel(v) <= 2 && all(v(:) >= 1) && ...
        all(v(:) == fix(v(:)));
    p.addParameter('tapStep', 1, okStep);
    p.addParameter('wmax', 0.5, ...
        @(v) isnumeric(v) && isscalar(v) && v >= 0 && v <= 0.5);
    p.addParameter('mode', 'complex', ...
        @(s) ischar(s) || (isstring(s) && isscalar(s)));
    p.addParameter('boundary', 'edge', ...
        @(s) ischar(s) || (isstring(s) && isscalar(s)));
    p.addParameter('nullGuard', 0.05, ...
        @(v) isnumeric(v) && isscalar(v) && v >= 0);
    p.parse(varargin{:});

    ts        = double(p.Results.tapStep);
    wmax      = double(p.Results.wmax);
    mode      = lower(char(p.Results.mode));
    boundary  = lower(char(p.Results.boundary));
    nullGuard = double(p.Results.nullGuard);
    if isscalar(ts)
        Lr = ts; La = ts;
    else
        Lr = ts(1); La = ts(2);
    end

    % 第 1 遍：距离向（列方向）
    [y, alphaRange] = sva_axis(double(img), Lr, wmax, mode, boundary, nullGuard);
    % 第 2 遍：方位向（转置成列方向后再做，Python 用 img.T）
    [yt, aaT] = sva_axis(y.', La, wmax, mode, boundary, nullGuard);
    y = yt.';
    alphaAzimuth = aaT.';
end
