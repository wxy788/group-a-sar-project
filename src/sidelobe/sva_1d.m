function [y, alpha] = sva_1d(g, varargin)
%SVA_1D 一维经典 SVA（空变加权），复数剖面适用。
%
%   Y = SVA_1D(G)                     对一维复数剖面做 SVA，L=1
%   Y = SVA_1D(G, 'tapStep', 4)      L = 过采样倍数 Q（实际用法）
%   [Y, ALPHA] = SVA_1D(...)          额外返回逐点 alpha 图
%
%   Name-Value（默认值与 Python sva.py::sva_1d 完全一致）：
%     'tapStep'    1       三点滤波器抽头间隔 L，必须 >= 1 的整数
%     'wmax'       0.5     alpha 上界（Hann）；设 0 为恒等变换，用于自检
%     'mode'       'complex' | 'split'（后者与 SVNN 官方 tools.py 对齐）
%     'boundary'   'edge'  | 'zero'
%     'nullGuard'  0.05    分母守卫相对门限；置 0 关闭
%
%   输入 G 会被拉成列向量，输出 Y 为同长度列向量（复数 double）。
%   要求 G 为**过采样**复数剖面；未过采样请先用 SVA_OVERSAMPLED。
%
%   示例：
%       prof = abs(img(:, 512));
%       [y, a] = sva_1d(img(:, 512), 'tapStep', 4);
%
%   See also SVA_2D, SVA_OVERSAMPLED, SVA_AXIS, SVA_SELFTEST.

    if ~isvector(g) || isempty(g)
        error('sva_1d:input', 'sva_1d 需要非空一维输入');
    end

    p = inputParser;
    p.addParameter('tapStep', 1, ...
        @(v) isnumeric(v) && isscalar(v) && v >= 1 && v == fix(v));
    p.addParameter('wmax', 0.5, ...
        @(v) isnumeric(v) && isscalar(v) && v >= 0 && v <= 0.5);
    p.addParameter('mode', 'complex', ...
        @(s) ischar(s) || (isstring(s) && isscalar(s)));
    p.addParameter('boundary', 'edge', ...
        @(s) ischar(s) || (isstring(s) && isscalar(s)));
    p.addParameter('nullGuard', 0.05, ...
        @(v) isnumeric(v) && isscalar(v) && v >= 0);
    p.parse(varargin{:});

    L         = double(p.Results.tapStep);
    wmax      = double(p.Results.wmax);
    mode      = lower(char(p.Results.mode));
    boundary  = lower(char(p.Results.boundary));
    nullGuard = double(p.Results.nullGuard);

    g = double(g(:));
    [y, alpha] = sva_axis(g, L, wmax, mode, boundary, nullGuard);
end
