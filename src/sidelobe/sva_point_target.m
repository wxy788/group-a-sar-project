function img = sva_point_target(N, Q, targets)
%SVA_POINT_TARGET 频域点目标复数图像合成，与 Python simulate.py::make_spectrum 等价。
%
%   IMG = SVA_POINT_TARGET(N, Q)              N×N，中心单点，支撑 M = N/Q
%   IMG = SVA_POINT_TARGET(N, Q, TARGETS)     TARGETS 为 struct 数组，字段：
%       r, a      0 起始的 FFT 采样坐标（默认 N/2，即图像中心）
%       amp       幅度（默认 1）
%       phase     相位（弧度，默认 0）
%
%   原理：在距离/方位频谱上放矩形支撑，每个散射点用线性相位斜坡定位，
%   再 ifft2 得到带 sinc 旁瓣的复数图像。支撑只占 FFT 带宽的 1/Q，
%   即 Q 倍过采样 —— 这是经典 SVA 的必要条件。
%
%   频率轴采用自然 FFT 顺序 k = [0..N/2-1, -N/2..-1]，
%   与 np.fft.fftfreq(N)*N 完全一致（不是 fftshift 后的顺序）。
%
%   示例：
%       g = sva_point_target(256, 4);
%       t = struct('r', 128, 'a', 128+6, 'amp', 0.05, 'phase', 0.7);
%       g2 = sva_point_target(256, 4, t);
%
%   See also SVA_2D, SVA_SELFTEST.

    if nargin < 2 || isempty(Q)
        Q = 4;
    end
    if nargin < 3 || isempty(targets)
        targets = struct('r', N/2, 'a', N/2, 'amp', 1, 'phase', 0);
    end

    M = N / Q;                       % 频谱支撑宽度
    k = 0:N-1;
    k(k >= N/2) = k(k >= N/2) - N;  % = np.fft.fftfreq(N)*N
    kr = k(:);                      % 距离向（第 1 维）
    ka = k(:).';                    % 方位向（第 2 维）
    mask = (abs(kr) <= M/2) * (abs(ka) <= M/2);

    S = zeros(N, N);
    for i = 1:numel(targets)
        t = targets(i);
        r0 = sva_field(t, 'r', N/2);
        a0 = sva_field(t, 'a', N/2);
        amp = sva_field(t, 'amp', 1);
        ph = sva_field(t, 'phase', 0);
        ramp = exp(-1j * 2*pi * (kr * r0 / N + ka * a0 / N));
        S = S + amp * exp(1j * ph) * mask .* ramp;
    end
    S = S * (N*N) / (M*M);          % amp=1 的孤立点峰值归一到 1
    img = ifft2(S);
end

function v = sva_field(s, name, dflt)
    if isfield(s, name) && ~isempty(s.(name))
        v = s.(name);
    else
        v = dflt;
    end
end
