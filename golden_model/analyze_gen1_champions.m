% analyze_gen1_champions.m
% Bit-exact MATLAB R2025b dissection of Generation-1 1D N=32 FFT Champions:
%   1) exp_00_baseline_v62 : Radix-2 DIT, Q1.14, /16384 truncate-toward-zero
%   2) exp_01_pease_speed  : DIF Mixed-Radix 4x8, Q1.14, (prod+8192)>>14 round
%   3) exp_03_r22sdf_miser : 5-Stage R22SDF, Q1.15 Gauss 3-mult + W8 2-DSP, (prod+16384)>>15 round
%
% Generates 3 publication-quality figures in golden_model/plots/:
%   fig1_spectrum_and_error.png  - Multi-tone magnitude spectrum (dB) & per-bin error (LSB)
%   fig2_stage_bitgrowth.png     - Stage-by-stage peak magnitude & signed bit growth (1,033 frames)
%   fig3_sqnr_and_pareto.png     - 1,000-frame SQNR distribution & Post-Route Latency vs Area Pareto

clear; clc; close all;
scriptDir = fileparts(mfilename('fullpath'));
plotDir   = fullfile(scriptDir, 'plots');
if ~exist(plotDir, 'dir'), mkdir(plotDir); end

% Load 33 core golden frames
raw  = fileread(fullfile(scriptDir, 'vectors', 'golden_vectors.json'));
data = jsondecode(raw);
numCore = length(data.core_frames);

% Trackers for 33 core frames + 1,000 LCG noise frames (exact seed 0x12345678 matching HLS TBs)
peak_r22 = zeros(1, 6); % [Input, Stg0, Stg1, Tw1/Stg2, Stg3/Tw2, Stg4_Out]
peak_dif = zeros(1, 5); % [Input, Half4, Stg1_R4, Stg2_Tw32, Stg3_R8_Out]

sigPowCore = 0; errPowCore_v62 = 0; errPowCore_e01 = 0; errPowCore_e03 = 0;
maxErr_e01 = 0; maxErr_e03 = 0; maxErr_v62 = 0;

% Save multi-tone (S5_multitone_dynrange) for Figure 1
mt_ref = []; mt_v62 = []; mt_e01 = []; mt_e03 = [];

for f = 1:numCore
    fr = data.core_frames(f);
    xr = int64(fr.in_re(:));
    xi = int64(fr.in_im(:));
    y_ref = fft(double(xr) + 1j*double(xi), 32);

    [y_v62]          = model_v62_dit(xr, xi);
    [y_e01, pk_d]    = model_exp01_dif4x8(xr, xi);
    [y_e03, pk_r]    = model_exp03_r22sdf(xr, xi);

    peak_dif = max(peak_dif, pk_d);
    peak_r22 = max(peak_r22, pk_r);

    sigPowCore     = sigPowCore     + sum(abs(y_ref).^2);
    errPowCore_v62 = errPowCore_v62 + sum(abs(y_v62 - y_ref).^2);
    errPowCore_e01 = errPowCore_e01 + sum(abs(y_e01 - y_ref).^2);
    errPowCore_e03 = errPowCore_e03 + sum(abs(y_e03 - y_ref).^2);

    maxErr_v62 = max(maxErr_v62, max(abs(y_v62 - y_ref)));
    maxErr_e01 = max(maxErr_e01, max(abs(y_e01 - y_ref)));
    maxErr_e03 = max(maxErr_e03, max(abs(y_e03 - y_ref)));

    if strcmp(fr.name, 'S5_multitone_dynrange')
        mt_ref = y_ref; mt_v62 = y_v62; mt_e01 = y_e01; mt_e03 = y_e03;
    end
end

% 1,000-frame deterministic LCG white-noise SQNR (matching C/C++ TB seed 0x12345678)
state = uint64(hex2dec('12345678'));
sigPow1k = 0; errPow1k_v62 = 0; errPow1k_e01 = 0; errPow1k_e03 = 0;
frameSqnr_v62 = zeros(1000, 1);
frameSqnr_e01 = zeros(1000, 1);
frameSqnr_e03 = zeros(1000, 1);

for t = 1:1000
    xr = zeros(32, 1, 'int64');
    xi = zeros(32, 1, 'int64');
    for n = 1:32
        state = mod(uint64(1664525) * state + uint64(1013904223), uint64(4294967296));
        xr(n) = int64(bitand(bitshift(state, -16), uint64(65535))) - 32768;
        state = mod(uint64(1664525) * state + uint64(1013904223), uint64(4294967296));
        xi(n) = int64(bitand(bitshift(state, -16), uint64(65535))) - 32768;
    end
    y_ref = fft(double(xr) + 1j*double(xi), 32);
    [y_v62]       = model_v62_dit(xr, xi);
    [y_e01, pk_d] = model_exp01_dif4x8(xr, xi);
    [y_e03, pk_r] = model_exp03_r22sdf(xr, xi);

    peak_dif = max(peak_dif, pk_d);
    peak_r22 = max(peak_r22, pk_r);

    sp = sum(abs(y_ref).^2);
    ev = sum(abs(y_v62 - y_ref).^2);
    e1 = sum(abs(y_e01 - y_ref).^2);
    e3 = sum(abs(y_e03 - y_ref).^2);

    sigPow1k     = sigPow1k + sp;
    errPow1k_v62 = errPow1k_v62 + ev;
    errPow1k_e01 = errPow1k_e01 + e1;
    errPow1k_e03 = errPow1k_e03 + e3;

    frameSqnr_v62(t) = 10*log10(sp / max(ev, 1e-12));
    frameSqnr_e01(t) = 10*log10(sp / max(e1, 1e-12));
    frameSqnr_e03(t) = 10*log10(sp / max(e3, 1e-12));

    maxErr_v62 = max(maxErr_v62, max(abs(y_v62 - y_ref)));
    maxErr_e01 = max(maxErr_e01, max(abs(y_e01 - y_ref)));
    maxErr_e03 = max(maxErr_e03, max(abs(y_e03 - y_ref)));
end

sqnr1k_v62 = 10*log10(sigPow1k / errPow1k_v62);
sqnr1k_e01 = 10*log10(sigPow1k / errPow1k_e01);
sqnr1k_e03 = 10*log10(sigPow1k / errPow1k_e03);
sqnrC_e01  = 10*log10(sigPowCore / errPowCore_e01);
sqnrC_e03  = 10*log10(sigPowCore / errPowCore_e03);

fprintf('=== BIT-EXACT MATLAB R2025b VERIFICATION (1,033 FRAMES) ===\n');
fprintf('exp_00_baseline_v62 (Q1.14 /16384):     SQNR_1k = %.2f dB | MaxErr = %.2f LSB\n', sqnr1k_v62, maxErr_v62);
fprintf('exp_01_pease_speed  (DIF 4x8 Q1.14 rn): SQNR_1k = %.2f dB | SQNR_core = %.2f dB | MaxErr = %.2f LSB\n', sqnr1k_e01, sqnrC_e01, maxErr_e01);
fprintf('exp_03_r22sdf_miser (R22SDF  Q1.15 rn): SQNR_1k = %.2f dB | SQNR_core = %.2f dB | MaxErr = %.2f LSB\n', sqnr1k_e03, sqnrC_e03, maxErr_e03);
fprintf('R22SDF Stage Peaks (max |Re|,|Im|): '); fprintf('%d ', peak_r22); fprintf('\n');
fprintf('R22SDF Signed Bits Needed:          '); fprintf('%.2f ', log2(double(peak_r22)+1)+1); fprintf('\n');
fprintf('DIF4x8 Stage Peaks (max |Re|,|Im|): '); fprintf('%d ', peak_dif); fprintf('\n');
fprintf('DIF4x8 Signed Bits Needed:          '); fprintf('%.2f ', log2(double(peak_dif)+1)+1); fprintf('\n');

% =========================================================================
% FIGURE 1: Multi-Tone Dynamic Range Spectrum & Per-Bin Error (LSB)
% =========================================================================
f1 = figure('Visible', 'off', 'Position', [100 100 1050 620], 'Color', 'w');
bins = 0:31;
ref_db = 20*log10(max(abs(mt_ref), 1e-3) / max(abs(mt_ref)));
e01_db = 20*log10(max(abs(mt_e01), 1e-3) / max(abs(mt_ref)));
e03_db = 20*log10(max(abs(mt_e03), 1e-3) / max(abs(mt_ref)));

subplot(2,1,1);
plot(bins, ref_db, 'k-o', 'LineWidth', 1.6, 'MarkerSize', 5, 'DisplayName', 'Ideal Double FFT'); hold on;
plot(bins, e01_db, 'r--s', 'LineWidth', 1.2, 'MarkerSize', 5, 'DisplayName', 'exp\_01 DIF 4x8 (Q1.14, 93.4 dB)');
plot(bins, e03_db, 'b-.^', 'LineWidth', 1.2, 'MarkerSize', 5, 'DisplayName', 'exp\_03 R22SDF (Q1.15, 96.2 dB)');
grid on; xlim([0 31]); ylim([-115 5]);
xlabel('Frequency Bin k'); ylabel('Normalized Magnitude (dB)');
title('Scenario 5 (Multi-Tone: 0 dBFS @ k=4, -42 dB @ k=6, -16 dB @ k=21): Spectrum & Noise Floor');
legend('Location', 'southwest');

subplot(2,1,2);
bar(bins, [abs(mt_v62 - mt_ref), abs(mt_e01 - mt_ref), abs(mt_e03 - mt_ref)], 'grouped');
grid on; xlim([-0.5 31.5]);
xlabel('Frequency Bin k'); ylabel('Absolute Complex Error (LSB)');
title('Per-Bin Quantization Error vs. Double-Precision Reference (Multi-Tone)');
legend({'Baseline V6.2 (Q1.14 /16384)', 'exp\_01 DIF 4x8 (Q1.14 Round)', 'exp\_03 R22SDF (Q1.15 Round)'}, 'Location', 'northeast');
exportgraphics(f1, fullfile(plotDir, 'fig1_spectrum_and_error.png'), 'Resolution', 180);

% =========================================================================
% FIGURE 2: Stage-by-Stage Worst-Case Bit Growth (1,033 Frames incl. Extrema)
% =========================================================================
f2 = figure('Visible', 'off', 'Position', [100 100 1050 480], 'Color', 'w');
subplot(1,2,1);
bits_r22_meas = log2(double(peak_r22) + 1) + 1;
bits_r22_alloc = [16, 17, 19, 20, 21, 22];
x1 = 1:6;
bar(x1, [bits_r22_meas(:), bits_r22_alloc(:)], 'grouped'); hold on;
yline(21, 'r--', '21-bit Signed Limit (OVERFLOW!)', 'LineWidth', 1.4, 'LabelVerticalAlignment', 'bottom');
yline(22, 'g--', '22-bit Signed (Safe, Fits DSP48E1 25b)', 'LineWidth', 1.4);
grid on; ylim([14 24]);
set(gca, 'XTick', x1, 'XTickLabel', {'In', 'Stg0(BF2I)', 'Stg1(BF2II)', 'Tw1+Stg2', 'Stg3+Tw2', 'Stg4(Out)'});
ylabel('Signed Bit Width'); title('exp\_03 R22SDF: Measured vs Allocated Bit-Growth');
legend({'Measured Peak (1,033 fr)', 'Allocated ap\_int<W>'}, 'Location', 'northwest');

subplot(1,2,2);
bits_dif_meas = log2(double(peak_dif) + 1) + 1;
bits_dif_alloc = [16, 17, 19, 20, 22];
x2 = 1:5;
bar(x2, [bits_dif_meas(:), bits_dif_alloc(:)], 'grouped'); hold on;
yline(21, 'r--', '21-bit Limit (OVERFLOW!)', 'LineWidth', 1.4, 'LabelVerticalAlignment', 'bottom');
yline(22, 'g--', '22-bit Safe Bound', 'LineWidth', 1.4);
grid on; ylim([14 24]);
set(gca, 'XTick', x2, 'XTickLabel', {'In', 'Load(H4)', 'Stg1(R4)', 'Stg2(W32)', 'Stg3(R8 Out)'});
ylabel('Signed Bit Width'); title('exp\_01 DIF 4x8: Measured vs Allocated Bit-Growth');
legend({'Measured Peak (1,033 fr)', 'Allocated ap\_int<W>'}, 'Location', 'northwest');
exportgraphics(f2, fullfile(plotDir, 'fig2_stage_bitgrowth.png'), 'Resolution', 180);

% =========================================================================
% FIGURE 3: 1,000-Frame SQNR Distribution & Vivado Post-Route Pareto Frontier
% =========================================================================
f3 = figure('Visible', 'off', 'Position', [100 100 1080 470], 'Color', 'w');
subplot(1,2,1);
histogram(frameSqnr_v62, 30, 'FaceColor', [0.6 0.6 0.6], 'FaceAlpha', 0.65, 'DisplayName', sprintf('V6.2 (%.2f dB)', sqnr1k_v62)); hold on;
histogram(frameSqnr_e01, 30, 'FaceColor', [0.85 0.33 0.1], 'FaceAlpha', 0.65, 'DisplayName', sprintf('exp\\_01 Q1.14 (%.2f dB)', sqnr1k_e01));
histogram(frameSqnr_e03, 30, 'FaceColor', [0.0 0.45 0.74], 'FaceAlpha', 0.65, 'DisplayName', sprintf('exp\\_03 Q1.15 (%.2f dB)', sqnr1k_e03));
grid on; xlabel('Frame SQNR (dB)'); ylabel('Frame Count (out of 1,000)');
title('1,000-Frame White-Noise SQNR Distribution');
legend('Location', 'northwest');

subplot(1,2,2);
% Real Vivado 2025.2 Post-Route measurements from docs/results.tsv
lat_ns = [383.46, 149.46, 975.41, 528.84];
luts   = [5978,   3247,   2460,   961];
dsps   = [16,     30,     5,      5];
names  = {'V6.2 Baseline (8x)', 'exp\_01 DIF 4x8 (8x)', 'exp\_02 DATAFLOW (1x, II=32)', 'exp\_03 R22SDF (1x, II=85)'};
colors = [0.5 0.5 0.5; 0.85 0.2 0.1; 0.2 0.65 0.2; 0.0 0.45 0.74];

scatter(lat_ns, luts, dsps*22 + 60, colors, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 1.2); hold on;
for i = 1:4
    dx = 22; dy = 180;
    if i == 3, dx = -310; dy = 260; end
    if i == 1, dx = -80; dy = -480; end
    text(lat_ns(i)+dx, luts(i)+dy, sprintf('%s\n[%.1f ns | %d LUT | %d DSP]', names{i}, lat_ns(i), luts(i), dsps(i)), 'FontSize', 8.5, 'FontWeight', 'bold');
end
grid on; xlim([0 1120]); ylim([0 6800]);
xlabel('True Post-Route Latency (ns) — Lower is Better');
ylabel('Post-Route Slice LUTs — Lower is Better');
title('Vivado 2025.2 Post-Route Pareto Map (Bubble Size = DSP48E1)');
exportgraphics(f3, fullfile(plotDir, 'fig3_sqnr_and_pareto.png'), 'Resolution', 180);

fprintf('Saved 3 figures to %s\n', plotDir);

% =========================================================================
% BIT-EXACT ARCHITECTURE MODELS
% =========================================================================
function y = model_v62_dit(xr, xi)
    tw_re = int64([16384,16069,15137,13623,11585,9102,6270,3196,0,-3196,-6270,-9102,-11585,-13623,-15137,-16069]);
    tw_im = int64([0,-3196,-6270,-9102,-11585,-13623,-15137,-16069,-16384,-16069,-15137,-13623,-11585,-9102,-6270,-3196]);
    idx = bitrevorder((0:31)') + 1;
    ar = xr(idx); ai = xi(idx);
    for s = 0:4
        half = 2^s; step = 2^(s+1); tw_stride = 16 / half;
        for base = 1:step:32
            for j = 0:(half-1)
                i0 = base + j; i1 = i0 + half;
                k  = j * tw_stride + 1;
                br = ar(i1); bi = ai(i1);
                pr = br*tw_re(k) - bi*tw_im(k);
                pi_v = br*tw_im(k) + bi*tw_re(k);
                tr = int64(fix(double(pr)/16384.0));
                ti = int64(fix(double(pi_v)/16384.0));
                u0r = ar(i0); u0i = ai(i0);
                ar(i0) = u0r + tr; ai(i0) = u0i + ti;
                ar(i1) = u0r - tr; ai(i1) = u0i - ti;
            end
        end
    end
    y = double(ar) + 1j*double(ai);
end

function [y, peaks] = model_exp01_dif4x8(xr, xi)
    TW32_RE = int64([16384,16069,15137,13623,11585,9102,6270,3196,0,-3196,-6270,-9102,-11585,-13623,-15137,-16069,-16384,-16069,-15137,-13623,-11585,-9102,-6270,-3196]);
    TW32_IM = int64([0,-3196,-6270,-9102,-11585,-13623,-15137,-16069,-16384,-16069,-15137,-13623,-11585,-9102,-6270,-3196,0,3196,6270,9102,11585,13623,15137,16069]);
    C45 = int64(11585);
    peaks = zeros(1, 5);
    peaks(1) = max(max(abs(xr)), max(abs(xi)));

    % On-the-fly Radix-4 first-half sums during INPUT_LOAD
    x0r = xr(1:8); x0i = xi(1:8); x1r = xr(9:16); x1i = xi(9:16);
    x2r = xr(17:24); x2i = xi(17:24); x3r = xr(25:32); x3i = xi(25:32);
    a0r = x0r + x2r; a0i = x0i + x2i; a1r = x0r - x2r; a1i = x0i - x2i;
    b0r = x1r + x3r; b0i = x1i + x3i; b1r = x1r - x3r; b1i = x1i - x3i;
    peaks(2) = max([abs(a0r); abs(a0i); abs(a1r); abs(a1i); abs(b0r); abs(b0i); abs(b1r); abs(b1i)]);

    out_re = zeros(4, 8, 'int64'); out_im = zeros(4, 8, 'int64');
    for k1 = 0:3
        k1_odd = mod(k1, 2) == 1;
        k1_hi  = k1 >= 2;
        yi_add = (k1 == 0) || (k1 == 3);
        if k1_odd, ar = a1r; ai = a1i; br = b1r; bi = b1i; tr_s1 = bi; ti_s1 = br;
        else,      ar = a0r; ai = a0i; br = b0r; bi = b0i; tr_s1 = br; ti_s1 = bi; end
        if k1_hi,  yr = ar - tr_s1; else, yr = ar + tr_s1; end
        if yi_add, yi = ai + ti_s1; else, yi = ai - ti_s1; end
        peaks(3) = max(peaks(3), max([abs(yr); abs(yi)]));

        % Stage 2: W32^(n2*k1)
        tr = zeros(8, 1, 'int64'); ti = zeros(8, 1, 'int64');
        tr(1) = yr(1); ti(1) = yi(1);
        for n2 = [1 2 3 5 6 7]
            m = n2 * k1 + 1;
            pr = yr(n2+1)*TW32_RE(m) - yi(n2+1)*TW32_IM(m) + 8192;
            pi_v = yr(n2+1)*TW32_IM(m) + yi(n2+1)*TW32_RE(m) + 8192;
            tr(n2+1) = int64(floor(double(pr)/16384.0));
            ti(n2+1) = int64(floor(double(pi_v)/16384.0));
        end
        cs = int64(floor(double((yr(5)+yi(5))*C45 + 8192)/16384.0));
        cd = int64(floor(double((yi(5)-yr(5))*C45 + 8192)/16384.0));
        if k1 == 0, tr(5) = yr(5); ti(5) = yi(5);
        elseif k1 == 1, tr(5) = cs; ti(5) = cd;
        elseif k1 == 2, tr(5) = yi(5); ti(5) = -yr(5);
        else, tr(5) = cd; ti(5) = -cs; end
        peaks(4) = max(peaks(4), max([abs(tr); abs(ti)]));

        % Stage 3: 8-point DIF DFT
        ur = tr(1:4) + tr(5:8); ui = ti(1:4) + ti(5:8);
        vr = tr(1:4) - tr(5:8); vi = ti(1:4) - ti(5:8);
        vpr = vr; vpi = vi;
        vpr(2) = int64(floor(double((vr(2)+vi(2))*C45 + 8192)/16384.0));
        vpi(2) = int64(floor(double((vi(2)-vr(2))*C45 + 8192)/16384.0));
        vpr(3) = vi(3); vpi(3) = -vr(3);
        vpr(4) = int64(floor(double((vi(4)-vr(4))*C45 + 8192)/16384.0));
        vpi(4) = int64(floor(double((vr(4)+vi(4))*(-C45) + 8192)/16384.0));

        pr2 = [ur(1)+ur(3); ur(2)+ur(4); ur(1)-ur(3); ui(2)-ui(4)];
        pi2 = [ui(1)+ui(3); ui(2)+ui(4); ui(1)-ui(3); ur(4)-ur(2)];
        qr2 = [vpr(1)+vpr(3); vpr(2)+vpr(4); vpr(1)-vpr(3); vpi(2)-vpi(4)];
        qi2 = [vpi(1)+vpi(3); vpi(2)+vpi(4); vpi(1)-vpi(3); vpr(4)-vpr(2)];

        row = k1 + 1;
        out_re(row, 1) = pr2(1)+pr2(2); out_im(row, 1) = pi2(1)+pi2(2);
        out_re(row, 5) = pr2(1)-pr2(2); out_im(row, 5) = pi2(1)-pi2(2);
        out_re(row, 3) = pr2(3)+pr2(4); out_im(row, 3) = pi2(3)+pi2(4);
        out_re(row, 7) = pr2(3)-pr2(4); out_im(row, 7) = pi2(3)-pi2(4);
        out_re(row, 2) = qr2(1)+qr2(2); out_im(row, 2) = qi2(1)+qi2(2);
        out_re(row, 6) = qr2(1)-qr2(2); out_im(row, 6) = qi2(1)-qi2(2);
        out_re(row, 4) = qr2(3)+qr2(4); out_im(row, 4) = qi2(3)+qi2(4);
        out_re(row, 8) = qr2(3)-qr2(4); out_im(row, 8) = qi2(3)-qi2(4);
    end
    peaks(5) = max(max(abs(out_re(:))), max(abs(out_im(:))));
    % Natural order k = 4*k2 + k1
    y = zeros(32, 1);
    for k2 = 0:7
        for k1 = 0:3
            y(4*k2 + k1 + 1) = double(out_re(k1+1, k2+1)) + 1j*double(out_im(k1+1, k2+1));
        end
    end
end

function [y, peaks] = model_exp03_r22sdf(xr, xi)
    W1_R = int64([32768,32768,32768,32768,32768,32768,32768,32768, ...
                  32768,30274,23170,12540,0,-12540,-23170,-30274, ...
                  32768,32138,30274,27246,23170,18205,12540,6393, ...
                  32768,27246,12540,-6393,-23170,-32138,-30274,-18205]);
    W1_IMR = int64([-32768,-32768,-32768,-32768,-32768,-32768,-32768,-32768, ...
                    -32768,-42814,-46340,-42814,-32768,-17734,0,17734, ...
                    -32768,-38531,-42814,-45451,-46340,-45451,-42814,-38531, ...
                    -32768,-45451,-42814,-25745,0,25745,42814,45451]);
    W1_RPI = int64([32768,32768,32768,32768,32768,32768,32768,32768, ...
                    32768,17734,0,-17734,-32768,-42814,-46340,-42814, ...
                    32768,25745,17734,9041,0,-9041,-17734,-25745, ...
                    32768,9041,-17734,-38531,-46340,-38531,-17734,9041]);
    C45 = int64(23170);

    buf0r = zeros(16,1,'int64'); buf0i = zeros(16,1,'int64');
    buf1r = zeros(8,1,'int64');  buf1i = zeros(8,1,'int64');
    d2r = zeros(4,1,'int64');    d2i = zeros(4,1,'int64');
    d3r = zeros(2,1,'int64');    d3i = zeros(2,1,'int64');
    d4r = int64(0);              d4i = int64(0);
    reord_r = zeros(32,1,'int64'); reord_i = zeros(32,1,'int64');

    peaks = zeros(1, 6);
    peaks(1) = max(max(abs(xr)), max(abs(xi)));

    for t = 0:84
        if t < 32, xin_r = xr(t+1); xin_i = xi(t+1);
        else,      xin_r = int64(0); xin_i = int64(0); end

        % Stage 0: BF2I (D=16)
        idx0 = mod(t, 16) + 1;
        sel0 = mod(floor(t/16), 2) == 1;
        d0r = buf0r(idx0); d0i = buf0i(idx0);
        if ~sel0, y0r = d0r; y0i = d0i; d0in_r = xin_r; d0in_i = xin_i;
        else,     y0r = d0r + xin_r; y0i = d0i + xin_i; d0in_r = d0r - xin_r; d0in_i = d0i - xin_i; end
        buf0r(idx0) = d0in_r; buf0i(idx0) = d0in_i;
        if t >= 16 && t < 48, peaks(2) = max(peaks(2), max(abs(y0r), abs(y0i))); end

        % Stage 1: BF2II (D=8)
        t1 = t - 16;
        idx1 = mod(t1, 8) + 1;
        sel1 = mod(floor(t1/8), 2) == 1;
        rot1 = mod(floor(t1/16), 2) == 1;
        d1r = buf1r(idx1); d1i = buf1i(idx1);
        if rot1, y0rr = y0i; y0ri = -y0r; else, y0rr = y0r; y0ri = y0i; end
        if ~sel1, y1r = d1r; y1i = d1i; d1in_r = y0r; d1in_i = y0i;
        else,     y1r = d1r + y0rr; y1i = d1i + y0ri; d1in_r = d1r - y0rr; d1in_i = d1i - y0ri; end
        buf1r(idx1) = d1in_r; buf1i(idx1) = d1in_i;
        if t >= 24 && t < 56, peaks(3) = max(peaks(3), max(abs(y1r), abs(y1i))); end

        % Twiddle 1: Gauss 3-mult Q1.15
        t2 = t - 24;
        tw1_idx = mod(t2, 32) + 1;
        s_xy = y1r + y1i;
        mk1 = s_xy * W1_R(tw1_idx);
        mk2 = y1r  * W1_IMR(tw1_idx);
        mk3 = y1i  * W1_RPI(tw1_idx);
        y1tw_r = int64(floor(double(mk1 - mk3 + 16384)/32768.0));
        y1tw_i = int64(floor(double(mk1 + mk2 + 16384)/32768.0));

        % Stage 2: BF2I (D=4)
        sel2 = mod(floor(t2/4), 2) == 1;
        d2out_r = d2r(4); d2out_i = d2i(4);
        if ~sel2, y2r = d2out_r; y2i = d2out_i; d2in_r = y1tw_r; d2in_i = y1tw_i;
        else,     y2r = d2out_r + y1tw_r; y2i = d2out_i + y1tw_i; d2in_r = d2out_r - y1tw_r; d2in_i = d2out_i - y1tw_i; end
        d2r = [d2in_r; d2r(1:3)]; d2i = [d2in_i; d2i(1:3)];
        if t >= 28 && t < 60, peaks(4) = max(peaks(4), max(abs(y2r), abs(y2i))); end

        % Stage 3: BF2II (D=2)
        t3 = t - 28;
        sel3 = mod(floor(t3/2), 2) == 1;
        rot3 = mod(floor(t3/4), 2) == 1;
        if rot3, y2rr = y2i; y2ri = -y2r; else, y2rr = y2r; y2ri = y2i; end
        d3out_r = d3r(2); d3out_i = d3i(2);
        if ~sel3, y3r = d3out_r; y3i = d3out_i; d3in_r = y2r; d3in_i = y2i;
        else,     y3r = d3out_r + y2rr; y3i = d3out_i + y2ri; d3in_r = d3out_r - y2rr; d3in_i = d3out_i - y2ri; end
        d3r = [d3in_r; d3r(1)]; d3i = [d3in_i; d3i(1)];

        % Twiddle 2: W8 (2-DSP pre-adder)
        t4 = t - 30;
        n0 = mod(t4, 2) == 1;
        q_idx = mod(floor(t4/2), 2)*2 + mod(floor(t4/4), 2);
        if n0, tw2_sel = q_idx; else, tw2_sel = 0; end
        p1 = int64(floor(double((y3r + y3i)*C45 + 16384)/32768.0));
        p2 = int64(floor(double((y3i - y3r)*C45 + 16384)/32768.0));
        if tw2_sel == 0,     y3tw_r = y3r;  y3tw_i = y3i;
        elseif tw2_sel == 1, y3tw_r = p1;   y3tw_i = p2;
        elseif tw2_sel == 2, y3tw_r = y3i;  y3tw_i = -y3r;
        else,                y3tw_r = p2;   y3tw_i = -p1; end
        if t >= 30 && t < 62, peaks(5) = max(peaks(5), max(abs(y3tw_r), abs(y3tw_i))); end

        % Stage 4: BF2I (D=1)
        if ~n0, y4r = d4r; y4i = d4i; d4in_r = y3tw_r; d4in_i = y3tw_i;
        else,   y4r = d4r + y3tw_r; y4i = d4i + y3tw_i; d4in_r = d4r - y3tw_r; d4in_i = d4i - y3tw_i; end
        d4r = d4in_r; d4i = d4in_i;

        if t >= 31 && t < 63
            t5 = t - 31;
            wr = bitrev5_scalar(t5) + 1;
            reord_r(wr) = y4r; reord_i(wr) = y4i;
            peaks(6) = max(peaks(6), max(abs(y4r), abs(y4i)));
        end
    end
    y = double(reord_r) + 1j*double(reord_i);
end

function r = bitrev5_scalar(x)
    b0 = mod(x, 2);
    b1 = mod(floor(x/2), 2);
    b2 = mod(floor(x/4), 2);
    b3 = mod(floor(x/8), 2);
    b4 = mod(floor(x/16), 2);
    r = b0*16 + b1*8 + b2*4 + b3*2 + b4;
end
