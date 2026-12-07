%% Лабораторная работа №4: Методы снижения пик-фактора OFDM сигналов
clear; clc; close all;
rng(42);

%% Общие параметры
Nfft       = 2048;          % Размер БПФ
z_dB       = 0:1:12;        % Пороги PAPR, дБ
M_mod      = 16;            % 16-QAM
N_used_def = 1200;          % Число ненулевых поднесущих
Ncp        = 256;           % Длина циклического префикса
pilot_step = 8;             % Шаг пилотных поднесущих

%% Задание 1: Зависимость CCDF пик-фактора от количества ненулевых поднесущих
N_used_list = [100, 256, 600, 1200, 2048];
N_sym_ccdf  = 10000;
ccdf_t1     = zeros(length(N_used_list), length(z_dB));

for i = 1:length(N_used_list)
    [X_freq, ~] = make_ofdm_grid(Nfft, N_used_list(i), N_sym_ccdf, M_mod);
    x_time = ifft(X_freq, Nfft, 1) * sqrt(Nfft);

    papr_dB = mag2db(peak2rms(x_time)).';
    ccdf_t1(i, :) = mean(papr_dB > z_dB, 1);
end

figure('Name', 'Задание 1: CCDF и число поднесущих', 'Color', 'w', 'Position', [80, 80, 720, 500]);
markers1 = {'-o', '-s', '-^', '-d', '-v'};
for i = 1:length(N_used_list)
    semilogy(z_dB, max(ccdf_t1(i, :), 1e-4), markers1{i}, 'LineWidth', 1.6, ...
        'DisplayName', sprintf('N_{used} = %d', N_used_list(i)));
    hold on;
end
grid on; ylim([5e-4 1.1]); xlim([0 12]);
xlabel('Порог z, дБ'); ylabel('CCDF = P(PAPR > z)');
title(sprintf('Задание 1: Зависимость CCDF от числа поднесущих (N_{fft} = %d)', Nfft));
legend('Location', 'southwest');

%% Задание 2: Влияние уровня клиппирования (без фильтрации) на CCDF, СПМ и помехоустойчивость
clip_cut_list = [58, 64, 70, 76]; % Доля срезаемой пиковой амплитуды, %
N_sym_t2      = 3000;
N_sym_psd     = 200;

[X_base_t2, used_idx_def] = make_ofdm_grid(Nfft, N_used_def, N_sym_t2, M_mod);
x_base_t2 = ifft(X_base_t2, Nfft, 1) * sqrt(Nfft);
A_peak_t2 = max(abs(x_base_t2(:)));
peak_to_rms_ref = A_peak_t2 / rms(x_base_t2(:));

[~, f_norm]    = calc_psd(x_base_t2(:, 1:N_sym_psd), Ncp, Nfft);
ccdf_clip_only = zeros(length(clip_cut_list), length(z_dB));
psd_clip_only  = zeros(length(clip_cut_list), length(f_norm));

for c_idx = 1:length(clip_cut_list)
    A_thresh = (1 - clip_cut_list(c_idx) / 100) * A_peak_t2;
    x_co = clip_and_filter(x_base_t2, A_thresh, [], 0);
    ccdf_clip_only(c_idx, :) = mean(mag2db(peak2rms(x_co)).' > z_dB, 1);
    [psd_clip_only(c_idx, :), ~] = calc_psd(x_co(:, 1:N_sym_psd), Ncp, Nfft);
end

EbN0_vec   = 0:2:16;
EbN0_th    = 0:0.5:16;
ber_theory = berawgn(EbN0_th, 'qam', M_mod);
N_sym_ber  = 1200;
ber_t2_co  = zeros(length(clip_cut_list), length(EbN0_vec));

for c_idx = 1:length(clip_cut_list)
    ber_t2_co(c_idx, :) = simulate_ofdm_ber(Nfft, used_idx_def, Ncp, pilot_step, M_mod, ...
        EbN0_vec, N_sym_ber, clip_cut_list(c_idx), peak_to_rms_ref, [], 0);
end

figure('Name', 'Задание 2: Уровень клиппирования', 'Color', 'w', 'Position', [40, 60, 1380, 450]);
cols2 = lines(length(clip_cut_list));

subplot(1, 3, 1);
for c_idx = 1:length(clip_cut_list)
    semilogy(z_dB, max(ccdf_clip_only(c_idx, :), 1e-4), '-o', 'Color', cols2(c_idx, :), ...
        'LineWidth', 1.6, 'MarkerSize', 4, 'DisplayName', sprintf('Срез %d%%', clip_cut_list(c_idx)));
    hold on;
end
grid on; ylim([5e-4 1.1]); xlim([0 12]);
xlabel('Порог z, дБ'); ylabel('CCDF = P(PAPR > z)');
title('CCDF пик-фактора');
legend('Location', 'southwest', 'FontSize', 8);

subplot(1, 3, 2);
for c_idx = 1:length(clip_cut_list)
    plot(f_norm, psd_clip_only(c_idx, :), '-', 'Color', cols2(c_idx, :), ...
        'LineWidth', 1.4, 'DisplayName', sprintf('Срез %d%%', clip_cut_list(c_idx)));
    hold on;
end
grid on; xlim([-0.5 0.5]); ylim([-50 2]);
xlabel('f / F_s'); ylabel('Нормированная СПМ, дБ');
title('Энергетический спектр');
legend('Location', 'south', 'FontSize', 8);

subplot(1, 3, 3);
semilogy(EbN0_th, ber_theory, 'k--', 'LineWidth', 1.8, 'DisplayName', sprintf('Теория (%d-QAM)', M_mod));
hold on;
for c_idx = 1:length(clip_cut_list)
    ber_plot = ber_t2_co(c_idx, :);
    ber_plot(ber_plot <= 0) = NaN;
    semilogy(EbN0_vec, ber_plot, '-o', 'Color', cols2(c_idx, :), ...
        'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', sprintf('Срез %d%%', clip_cut_list(c_idx)));
end
grid on; xlim([0 16]); ylim([1e-6 1]);
xlabel('E_b / N_0, дБ'); ylabel('BER');
title('Помехоустойчивость (АБГШ)');
legend('Location', 'southwest', 'FontSize', 8);
sgtitle('Задание 2: Влияние уровня клиппирования без фильтрации (доля срезания пика)');

%% Задание 3: Влияние количества итераций клиппирования и неидеальной фильтрации
clip_cut_fixed = 65;                
A_fixed        = (1 - clip_cut_fixed / 100) * A_peak_t2;
N_iter_list    = [1, 2, 3, 5];
H_lpf          = make_lpf_mask(Nfft, N_used_def);

ccdf_iter_res = zeros(length(N_iter_list), length(z_dB));
psd_iter_res  = zeros(length(N_iter_list), length(f_norm));
ber_iter_res  = zeros(length(N_iter_list), length(EbN0_vec));

for it_idx = 1:length(N_iter_list)
    n_it = N_iter_list(it_idx);
    x_it = clip_and_filter(x_base_t2, A_fixed, H_lpf, n_it);
    ccdf_iter_res(it_idx, :) = mean(mag2db(peak2rms(x_it)).' > z_dB, 1);
    [psd_iter_res(it_idx, :), ~] = calc_psd(x_it(:, 1:N_sym_psd), Ncp, Nfft);
    ber_iter_res(it_idx, :) = simulate_ofdm_ber(Nfft, used_idx_def, Ncp, pilot_step, M_mod, ...
        EbN0_vec, N_sym_ber, clip_cut_fixed, peak_to_rms_ref, H_lpf, n_it);
end

figure('Name', 'Задание 3: Число итераций', 'Color', 'w', 'Position', [40, 60, 1380, 450]);
cols3 = lines(length(N_iter_list));

subplot(1, 3, 1);
for it_idx = 1:length(N_iter_list)
    semilogy(z_dB, max(ccdf_iter_res(it_idx, :), 1e-4), '-o', 'Color', cols3(it_idx, :), ...
        'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', sprintf('Clip+Filter x%d', N_iter_list(it_idx)));
    hold on;
end
grid on; ylim([5e-4 1.1]); xlim([0 12]);
xlabel('Порог z, дБ'); ylabel('CCDF = P(PAPR > z)');
title('CCDF пик-фактора');
legend('Location', 'southwest', 'FontSize', 8);

subplot(1, 3, 2);
for it_idx = 1:length(N_iter_list)
    plot(f_norm, psd_iter_res(it_idx, :), '-', 'Color', cols3(it_idx, :), ...
        'LineWidth', 1.5, 'DisplayName', sprintf('Clip+Filter x%d', N_iter_list(it_idx)));
    hold on;
end
grid on; xlim([-0.5 0.5]); ylim([-50 2]);
xlabel('f / F_s'); ylabel('Нормированная СПМ, дБ');
title('Энергетический спектр');
legend('Location', 'south', 'FontSize', 8);

subplot(1, 3, 3);
semilogy(EbN0_th, ber_theory, 'k--', 'LineWidth', 1.8, 'DisplayName', sprintf('Теория (%d-QAM)', M_mod));
hold on;
for it_idx = 1:length(N_iter_list)
    ber_plot = ber_iter_res(it_idx, :);
    ber_plot(ber_plot <= 0) = NaN;
    semilogy(EbN0_vec, ber_plot, '-o', 'Color', cols3(it_idx, :), ...
        'LineWidth', 1.4, 'MarkerSize', 4, 'DisplayName', sprintf('Clip+Filter x%d', N_iter_list(it_idx)));
end
grid on; xlim([0 16]); ylim([1e-6 1]);
xlabel('E_b / N_0, дБ'); ylabel('BER');
title('Помехоустойчивость (АБГШ)');
legend('Location', 'southwest', 'FontSize', 8);
sgtitle(sprintf('Задание 3: Влияние числа итераций клиппирования и фильтрации (срез %d%%)', clip_cut_fixed));

%% Задание 4: Влияние количества последовательностей в алгоритме SLM на CCDF
N_slm_list = [2, 4, 8, 16, 32];
N_sym_slm  = 2500;
[X_base_slm, ~] = make_ofdm_grid(Nfft, N_used_def, N_sym_slm, M_mod);
ccdf_slm   = zeros(length(N_slm_list), length(z_dB));

for s_idx = 1:length(N_slm_list)
    papr_slm_dB = apply_slm(X_base_slm, Nfft, N_slm_list(s_idx));
    ccdf_slm(s_idx, :) = mean(papr_slm_dB > z_dB, 1);
end

figure('Name', 'Задание 4: Алгоритм SLM', 'Color', 'w', 'Position', [80, 80, 720, 500]);
markers4 = {'-o', '-^', '-d', '-v', '-p'};
for s_idx = 1:length(N_slm_list)
    semilogy(z_dB, max(ccdf_slm(s_idx, :), 1e-4), markers4{s_idx}, ...
        'LineWidth', 1.6, 'DisplayName', sprintf('N_{slm} = %d', N_slm_list(s_idx)));
    hold on;
end
grid on; ylim([5e-4 1.1]); xlim([0 12]);
xlabel('Порог z, дБ'); ylabel('CCDF = P(PAPR > z)');
title(sprintf('Задание 4: Алгоритм SLM (N_{fft} = %d, N_{used} = %d)', Nfft, N_used_def));
legend('Location', 'southwest');

%% Задание 5: Влияние количества блоков в алгоритме PTS на CCDF
M_blocks_list = [2, 4, 8];
N_sym_pts     = 1500;
[X_base_pts, ~] = make_ofdm_grid(Nfft, N_used_def, N_sym_pts, M_mod);
ccdf_pts      = zeros(length(M_blocks_list), length(z_dB));

for m_idx = 1:length(M_blocks_list)
    papr_pts_dB = apply_pts(X_base_pts, Nfft, used_idx_def, M_blocks_list(m_idx));
    ccdf_pts(m_idx, :) = mean(papr_pts_dB > z_dB, 1);
end

figure('Name', 'Задание 5: Алгоритм PTS', 'Color', 'w', 'Position', [100, 100, 720, 500]);
markers5 = {'-o', '-^', '-d'};
for m_idx = 1:length(M_blocks_list)
    semilogy(z_dB, max(ccdf_pts(m_idx, :), 1e-4), markers5{m_idx}, ...
        'LineWidth', 1.6, 'DisplayName', sprintf('M = %d блоков', M_blocks_list(m_idx)));
    hold on;
end
grid on; ylim([5e-4 1.1]); xlim([0 12]);
xlabel('Порог z, дБ'); ylabel('CCDF = P(PAPR > z)');
title(sprintf('Задание 5: Алгоритм PTS (N_{fft} = %d, N_{used} = %d)', Nfft, N_used_def));
legend('Location', 'southwest');

%% Локальные функции

function [X_freq, used_idx] = make_ofdm_grid(Nfft, N_used, N_sym, M_mod)
    if N_used >= Nfft
        used_idx = (1:Nfft).';
    else
        half_u = floor(N_used / 2);
        used_idx = [2 : half_u + 1, (Nfft - half_u + 1) : Nfft].';
    end
    X_freq = zeros(Nfft, N_sym);
    X_freq(used_idx, :) = qammod(randi([0 M_mod-1], length(used_idx), N_sym), M_mod, 'UnitAveragePower', true);
end

function H_lpf = make_lpf_mask(Nfft, N_used)
    
    f_norm     = [0 : Nfft/2 - 1, -Nfft/2 : -1].' / Nfft;
    f_edge     = floor(N_used / 2) / Nfft;
    bw_trans   = 0.14;
    stop_floor = 0.03;

    H_lpf = ones(Nfft, 1);
    idx_t = abs(f_norm) > f_edge & abs(f_norm) <= f_edge + bw_trans;
    H_lpf(idx_t) = stop_floor + (1 - stop_floor) * 0.5 * ...
        (1 + cos(pi * (abs(f_norm(idx_t)) - f_edge) / bw_trans));
    H_lpf(abs(f_norm) > f_edge + bw_trans) = stop_floor;
end

function [psd_dB, f_norm] = calc_psd(x_time, Ncp, Nfft)
    tx_stream = reshape([x_time(end - Ncp + 1 : end, :); x_time], [], 1);
    [pxx, f_norm] = pwelch(tx_stream, hann(Nfft), Nfft/2, Nfft, 1, 'centered');
    psd_dB = pow2db(pxx / max(pxx) + eps);
end

function x_out = clip_and_filter(x_in, A_thresh, H_filt, n_iter)
    Nfft = size(x_in, 1);
    x_out = x_in .* (A_thresh ./ max(A_thresh, abs(x_in)));

    for it = 1:n_iter
        if it > 1
            x_out = x_out .* (A_thresh ./ max(A_thresh, abs(x_out)));
        end
        X_tmp = fft(x_out, Nfft, 1) / sqrt(Nfft);
        x_out = ifft(X_tmp .* H_filt, Nfft, 1) * sqrt(Nfft);
    end
end

function papr_best_dB = apply_slm(X_freq, Nfft, N_slm)
    P_seq = ones(Nfft, N_slm);
    if N_slm > 1
        P_seq(:, 2:end) = 2 * randi([0 1], Nfft, N_slm - 1) - 1;
    end

    papr_best_dB = inf(size(X_freq, 2), 1);
    for u = 1:N_slm
        x_cand = ifft(X_freq .* P_seq(:, u), Nfft, 1) * sqrt(Nfft);
        papr_best_dB = min(papr_best_dB, mag2db(peak2rms(x_cand)).');
    end
end

function papr_best_dB = apply_pts(X_freq, Nfft, used_idx, M_blocks)
    N_sym = size(X_freq, 2);
    edges = round(linspace(1, length(used_idx) + 1, M_blocks + 1));
    num_comb = 2^(M_blocks - 1);
    B_mat = ones(M_blocks, num_comb);
    for c = 0:num_comb-1
        B_mat(2:end, c+1) = 1 - 2 * bitget(c, 1:M_blocks-1).';
    end

    papr_best_dB = zeros(N_sym, 1);
    x_parts = zeros(Nfft, M_blocks);
    for s = 1:N_sym
        for m = 1:M_blocks
            X_part = zeros(Nfft, 1);
            idx_m = used_idx(edges(m) : edges(m+1)-1);
            X_part(idx_m) = X_freq(idx_m, s);
            x_parts(:, m) = ifft(X_part, Nfft) * sqrt(Nfft);
        end
        papr_best_dB(s) = min(mag2db(peak2rms(x_parts * B_mat)));
    end
end

function ber_vec = simulate_ofdm_ber(Nfft, used_idx, Ncp, pilot_step, M_mod, ...
                                     EbN0_vec, N_sym, clip_cut_pct, peak_to_rms_ref, H_filt, n_iter)
    k_bits = log2(M_mod);
    N_u = length(used_idx);

    pilot_idx = used_idx(1:pilot_step:N_u);
    data_idx  = setdiff(used_idx, pilot_idx, 'stable');
    pilot_val = qammod(randi([0 3], length(pilot_idx), 1), 4, 'UnitAveragePower', true);

    tx_bits = randi([0 1], length(data_idx) * k_bits, N_sym);
    X_freq  = zeros(Nfft, N_sym);
    X_freq(data_idx, :)  = qammod(tx_bits, M_mod, 'InputType', 'bit', 'UnitAveragePower', true);
    X_freq(pilot_idx, :) = repmat(pilot_val, 1, N_sym);

    x_time = ifft(X_freq, Nfft, 1) * sqrt(Nfft);
    A_thresh = (1 - clip_cut_pct / 100) * peak_to_rms_ref * rms(x_time(:));
    x_time = clip_and_filter(x_time, A_thresh, H_filt, n_iter);

    tx_stream = reshape([x_time(end - Ncp + 1 : end, :); x_time], [], 1);
    snr_offset = pow2db(k_bits * N_u / Nfft);
    ber_vec = zeros(1, length(EbN0_vec));

    for idx = 1:length(EbN0_vec)
        rx_stream = awgn(tx_stream, EbN0_vec(idx) + snr_offset, 'measured');
        rx_mat = reshape(rx_stream, Nfft + Ncp, N_sym);
        Y_freq = fft(rx_mat(Ncp + 1 : end, :), Nfft, 1) / sqrt(Nfft);

        H_est  = mean(Y_freq(pilot_idx, :) ./ pilot_val, 'all');
        rx_bits = qamdemod(Y_freq(data_idx, :) / H_est, M_mod, 'OutputType', 'bit', 'UnitAveragePower', true);
        ber_vec(idx) = mean(tx_bits ~= rx_bits, 'all');
    end
end
