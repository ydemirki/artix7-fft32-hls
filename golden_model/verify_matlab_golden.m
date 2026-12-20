% verify_matlab_golden.m
% Cross-checks Python-generated golden_vectors.json against MATLAB R2025b native double fft()
% and evaluates bit-exact Q1.14 fixed-point SQNR (Trunc-to-Zero vs Round-to-Nearest).

clear; clc;
scriptDir = fileparts(mfilename('fullpath'));
jsonPath = fullfile(scriptDir, 'vectors', 'golden_vectors.json');
raw = fileread(jsonPath);
data = jsondecode(raw);

numFrames = length(data.core_frames);
maxDoubleDiff = 0.0;

for f = 1:numFrames
    fr = data.core_frames(f);
    x = double(fr.in_re(:)) + 1j * double(fr.in_im(:));
    y_mat = fft(x, 32);
    y_py  = double(fr.ref_re(:)) + 1j * double(fr.ref_im(:));
    diff = max(abs(y_mat - y_py));
    if diff > maxDoubleDiff
        maxDoubleDiff = diff;
    end
end

fprintf('MATLAB R2025b vs Python Golden Double FFT Max Discrepancy: %.3e\n', maxDoubleDiff);
assert(maxDoubleDiff < 1e-8, 'Golden double reference mismatch!');

% Bit-exact 32-point Radix-2 DIT fixed-point model comparison on 1000 random white-noise frames
rng(20261220);
tw_k = (0:15)';
tw_re = round(16384 * cos(-2*pi*tw_k/32));
tw_im = round(16384 * sin(-2*pi*tw_k/32));

sigPow = 0.0;
errPowTrunc0 = 0.0;
errPowRound  = 0.0;

for t = 1:1000
    xr = randi([-32768, 32767], 32, 1);
    xi = randi([-32768, 32767], 32, 1);
    y_ref = fft(xr + 1j*xi, 32);
    sigPow = sigPow + sum(abs(y_ref).^2);

    y_t0 = sim_radix2_q14(xr, xi, tw_re, tw_im, false);
    y_rn = sim_radix2_q14(xr, xi, tw_re, tw_im, true);

    errPowTrunc0 = errPowTrunc0 + sum(abs(y_t0 - y_ref).^2);
    errPowRound  = errPowRound  + sum(abs(y_rn - y_ref).^2);
end

sqnr_t0 = 10 * log10(sigPow / errPowTrunc0);
sqnr_rn = 10 * log10(sigPow / errPowRound);
fprintf('1000-Frame White Noise SQNR (22-bit unscaled, Q1.14 twiddles):\n');
fprintf('  Truncate-toward-zero (/16384, Baseline-V6.2): %.2f dB\n', sqnr_t0);
fprintf('  Round-to-nearest ((x+8192)>>14, DSP48E1 C-port): %.2f dB (+%.2f dB gain!)\n', sqnr_rn, sqnr_rn - sqnr_t0);

function y = sim_radix2_q14(xr, xi, tw_re, tw_im, use_round)
    % Bit-reversal
    idx = bitrevorder((0:31)') + 1;
    ar = int64(xr(idx));
    ai = int64(xi(idx));
    for s = 0:4
        half = 2^s;
        step = 2^(s+1);
        tw_stride = 16 / half;
        for base = 1:step:32
            for j = 0:(half-1)
                i0 = base + j;
                i1 = i0 + half;
                k  = j * tw_stride + 1;
                wr = int64(tw_re(k));
                wi = int64(tw_im(k));
                br = ar(i1); bi = ai(i1);
                pr = br * wr - bi * wi;
                pi_v = br * wi + bi * wr;
                if use_round
                    tr = floor(double(pr + 8192) / 16384.0);
                    ti = floor(double(pi_v + 8192) / 16384.0);
                else
                    tr = fix(double(pr) / 16384.0);
                    ti = fix(double(pi_v) / 16384.0);
                end
                tr = int64(tr); ti = int64(ti);
                u0r = ar(i0); u0i = ai(i0);
                ar(i0) = u0r + tr; ai(i0) = u0i + ti;
                ar(i1) = u0r - tr; ai(i1) = u0i - ti;
            end
        end
    end
    y = double(ar) + 1j * double(ai);
end
