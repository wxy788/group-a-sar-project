function [y, alphaRange, alphaAzimuth] = sva_oversampled(img, varargin)
%SVA_OVERSAMPLED 对未过采样（或过采样不足）的复数图像做 SVA 的便捷入口。
%
%   Y = SVA_OVERSAMPLED(IMG)                     频谱补零插值 4 倍 -> SVA -> 降采样
%   Y = SVA_OVERSAMPLED(IMG, 'oversample', 4, 'decimate', false)
%
%   流程与 Python sva.py::sva_oversampled 逐行等价：
%     fftshift(fft2) 补零到 q 倍 -> SVA(tapStep=q) -> 抗混叠低通降采样回原网格。
%   插值只增加采样点、不增加信息，因此可用于真实 SM SLC 复数小块。
%   'decimate'=false 时返回 q 倍尺寸的结果（真实 SLC 定性适配建议保留过采样网格，
%   因为空变滤波会引入少量带外分量，降采样的抗混叠低通会削弱抑制效果）。
%
%   Name-Value：
%     'oversample'  4        插值倍数 q，同时作为抽头间隔 L
%     'decimate'    true     是否降采样回原尺寸
%     'wmax' / 'mode' / 'boundary' / 'nullGuard'：原样传给 SVA_2D
%
%   'wmax'=0 且 'decimate'=true 时本函数为恒等变换（数值误差 ~1e-15）。
%
%   See also SVA_2D, OVERSAMPLE_IMAGE 的 Python 版。

    if ~ismatrix(img) || isempty(img)
        error('sva_oversampled:input', '需要非空二维复数图像');
    end

    p = inputParser;
    p.addParameter('oversample', 4, ...
        @(v) isnumeric(v) && isscalar(v) && v >= 1 && v == fix(v));
    p.addParameter('decimate', true, ...
        @(v) islogical(v) || (isnumeric(v) && isscalar(v)));
    p.addParameter('wmax', 0.5, ...
        @(v) isnumeric(v) && isscalar(v) && v >= 0 && v <= 0.5);
    p.addParameter('mode', 'complex', ...
        @(s) ischar(s) || (isstring(s) && isscalar(s)));
    p.addParameter('boundary', 'edge', ...
        @(s) ischar(s) || (isstring(s) && isscalar(s)));
    p.addParameter('nullGuard', 0.05, ...
        @(v) isnumeric(v) && isscalar(v) && v >= 0);
    p.parse(varargin{:});

    q = double(p.Results.oversample);
    wmax = double(p.Results.wmax);
    mode = lower(char(p.Results.mode));
    boundary = lower(char(p.Results.boundary));
    nullGuard = double(p.Results.nullGuard);

    up = sva_interp(double(img), q);
    [yup, alphaRange, alphaAzimuth] = sva_2d(up, 'tapStep', q, ...
        'wmax', wmax, 'mode', mode, 'boundary', boundary, ...
        'nullGuard', nullGuard);

    if p.Results.decimate
        y = sva_decim(yup, q);
    else
        y = yup;
    end
end

function up = sva_interp(img, q)
% 与 Python _fft_interpolate 一致：中心补零、乘 q^2 保持峰值幅度。
    [H, W] = size(img);
    S = fftshift(fft2(img));
    big = zeros(H*q, W*q);
    r0 = floor((H*q - H)/2);
    c0 = floor((W*q - W)/2);
    big(r0+1:r0+H, c0+1:c0+W) = S;
    up = ifft2(ifftshift(big)) * (q*q);
end

function y = sva_decim(img, q)
% 与 Python _fft_decimate 一致：截中心频谱、除 q^2 复原幅度。
    [H, W] = size(img);
    h = floor(H/q); w = floor(W/q);
    S = fftshift(fft2(img));
    r0 = floor((H - h)/2);
    c0 = floor((W - w)/2);
    crop = S(r0+1:r0+h, c0+1:c0+w);
    y = ifft2(ifftshift(crop)) / (q*q);
end
