function [y, alpha] = sva_axis(g, L, wmax, mode, boundary, nullGuard)
%SVA_AXIS 经典 SVA 的公共内核：沿第 1 维（列方向）做三点空变加权。
%
%   [Y, ALPHA] = SVA_AXIS(G, L, WMAX, MODE, BOUNDARY, NULLGUARD)
%
%   G          二维复数数组，待处理方向为第 1 维；sva_2d 会把方位向转置后传入
%   L          抽头间隔（= 过采样倍数 Q）
%   WMAX       alpha 上界，经典值 0.5（Hann）；0 表示恒等变换
%   MODE       'complex'（复数最小二乘，默认）| 'split'（SVNN 官方实虚分离）
%   BOUNDARY   'edge'（复制边缘，等价 np.pad(mode='edge')）| 'zero'
%   NULLGUARD  分母守卫相对门限；0 表示关闭
%
%   与 Python src/sidelobe/sva.py::_sva_axis 逐行等价：
%       B      = g(n-L) + g(n+L)
%       alpha* = -Re{g .* conj(B)} ./ |B|^2,  alpha = clip(alpha*, 0, wmax)
%       y      = g + alpha .* B
%   内部统一转 double，与 NumPy 的 complex128 计算精度对齐。
%
%   See also SVA_1D, SVA_2D, SVA_OVERSAMPLED.

    g = double(g);
    [n, m] = size(g);
    epsVal = 1e-30;

    switch lower(boundary)
        case 'edge'
            top = repmat(g(1, :), L, 1);
            bot = repmat(g(end, :), L, 1);
        case {'zero', 'constant'}
            top = zeros(L, m);
            bot = zeros(L, m);
        otherwise
            error('sva_axis:boundary', 'boundary 只支持 ''edge'' 或 ''zero''');
    end
    gp = [top; g; bot];
    B = gp(1:n, :) + gp(2*L+1:2*L+n, :);

    switch lower(mode)
        case 'complex'
            denom = max(abs(B).^2, epsVal);
            alpha = -real(g .* conj(B)) ./ denom;
            alpha = min(max(alpha, 0), wmax);
            if nullGuard > 0
                alpha(abs(B) < nullGuard * abs(g)) = 0;
            end
            y = g + alpha .* B;
        case 'split'
            ar = sva_split_alpha(real(g), real(B), wmax, epsVal);
            ai = sva_split_alpha(imag(g), imag(B), wmax, epsVal);
            if nullGuard > 0
                ar(abs(real(B)) < nullGuard * abs(real(g))) = 0;
                ai(abs(imag(B)) < nullGuard * abs(imag(g))) = 0;
            end
            y = complex(real(g) + ar .* real(B), imag(g) + ai .* imag(B));
            alpha = 0.5 * (ar + ai);
        otherwise
            error('sva_axis:mode', 'mode 只支持 ''complex'' 或 ''split''');
    end
end

function a = sva_split_alpha(a, b, wmax, epsVal)
% 与 Python _alpha_split_real 一致：b≈0 时按 SVNN 官方分支退到 wmax，再 clip 到 [0,wmax]。
    out = wmax .* ones(size(a));
    nz = abs(b) > epsVal;
    out(nz) = -a(nz) ./ b(nz);
    out = min(max(out, 0), wmax);
    a = out;
end
