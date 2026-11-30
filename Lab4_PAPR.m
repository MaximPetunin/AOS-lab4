clear; clc; close all;
rng(42);

%% Общие параметры
Nfft       = 2048;          % Размер БПФ
z_dB       = 0:1:12;        % Пороги PAPR, дБ
M_mod      = 16;            % 16-QAM
N_used_def = 1200;          % Число ненулевых поднесущих
Ncp        = 256;           % Длина циклического префикса
pilot_step = 8;             % Шаг пилотных поднесущих

fprintf('Лабораторная работа №4: Nfft=%d, N_used=%d, %d-QAM\n\n', Nfft, N_used_def, M_mod);

%% Задание 1: Зависимость CCDF пик-фактора от количества ненулевых поднесущих
fprintf('[1/5] Задание 1: CCDF от числа поднесущих...\n');

N_used_list = [100, 256, 600, 1200, 2048];
N_sym_ccdf  = 10000;
ccdf_t1     = zeros(length(N_used_list), length(z_dB));

for i = 1:length(N_used_list)
    [X_freq, ~] = make_ofdm_grid(Nfft, N_used_list(i), N_sym_ccdf, M_mod);
    x_time = ifft(X_freq, Nfft, 1) * sqrt(Nfft);

    papr_dB = mag2db(peak2rms(x_time)).';
    ccdf_t1(i, :) = mean(papr_dB > z_dB, 1);

    fprintf('  N_used = %4d: медиана = %.2f дБ, P(PAPR > 10 дБ) = %.4f\n', ...
        N_used_list(i), median(papr_dB), ccdf_t1(i, z_dB == 10));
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

%% Задание 2: Влияние уровня клиппирования на CCDF, СПМ и помехоустойчивость
fprintf('\n[2/5] Задание 2: Влияние уровня клиппирования...\n');

CR_list   = [1.0, 1.2, 1.5, 2.0]; % Уровень ограничения A / sigma_rms
N_sym_t2  = 3000;
N_sym_psd = 200;

[X_base_t2, used_idx_def] = make_ofdm_grid(Nfft, N_used_def, N_sym_t2, M_mod);
x_base_t2 = ifft(X_base_t2, Nfft, 1) * sqrt(Nfft);
A_rms_ref = rms(x_base_t2(:));

ccdf_orig_t2 = mean(mag2db(peak2rms(x_base_t2)).' > z_dB, 1);
[psd_orig, f_norm] = calc_psd(x_base_t2(:, 1:N_sym_psd), Ncp, Nfft);

ccdf_clip_only = zeros(length(CR_list), length(z_dB));
ccdf_clip_filt = zeros(length(CR_list), length(z_dB));
psd_clip_only  = zeros(length(CR_list), length(f_norm));
psd_clip_filt  = zeros(length(CR_list), length(f_norm));

for c_idx = 1:length(CR_list)
    A_thresh = CR_list(c_idx) * A_rms_ref;

    x_co = clip_and_filter(x_base_t2, A_thresh, used_idx_def, 0);
    ccdf_clip_only(c_idx, :) = mean(mag2db(peak2rms(x_co)).' > z_dB, 1);
    [psd_clip_only(c_idx, :), ~] = calc_psd(x_co(:, 1:N_sym_psd), Ncp, Nfft);

    x_cf = clip_and_filter(x_base_t2, A_thresh, used_idx_def, 1);
    ccdf_clip_filt(c_idx, :) = mean(mag2db(peak2rms(x_cf)).' > z_dB, 1);
    [psd_clip_filt(c_idx, :), ~] = calc_psd(x_cf(:, 1:N_sym_psd), Ncp, Nfft);
end

EbN0_vec    = 0:2:16;
N_sym_ber   = 600;
ber_orig_t2 = simulate_ofdm_ber(Nfft, used_idx_def, Ncp, pilot_step, M_mod, EbN0_vec, N_sym_ber, Inf, 0);
ber_t2_cf   = zeros(length(CR_list), length(EbN0_vec));

for c_idx = 1:length(CR_list)
    CR = CR_list(c_idx);
    ber_t2_cf(c_idx, :) = simulate_ofdm_ber(Nfft, used_idx_def, Ncp, pilot_step, M_mod, EbN0_vec, N_sym_ber, CR, 1);
    fprintf('  CR = %.1f (%.1f дБ): BER(14 дБ) = %.2e\n', ...
        CR, mag2db(CR), ber_t2_cf(c_idx, EbN0_vec == 14));
end

figure('Name', 'Задание 2: Уровень клиппирования', 'Color', 'w', 'Position', [40, 60, 1380, 450]);
cols2 = lines(length(CR_list));

subplot(1, 3, 1);
semilogy(z_dB, max(ccdf_orig_t2, 1e-4), 'k--', 'LineWidth', 1.8, 'DisplayName', 'Без клиппирования');
hold on;
for c_idx = 1:length(CR_list)
    semilogy(z_dB, max(ccdf_clip_only(c_idx, :), 1e-4), '-', 'Color', cols2(c_idx, :), ...
        'LineWidth', 1.5, 'DisplayName', sprintf('Clip CR=%.1f', CR_list(c_idx)));
    semilogy(z_dB, max(ccdf_clip_filt(c_idx, :), 1e-4), ':o', 'Color', cols2(c_idx, :), ...
        'LineWidth', 1.3, 'MarkerSize', 4, 'DisplayName', sprintf('Clip+Filt CR=%.1f', CR_list(c_idx)));
end
grid on; ylim([5e-4 1.1]); xlim([0 12]);
xlabel('Порог z, дБ'); ylabel('CCDF = P(PAPR > z)');
title('CCDF пик-фактора');
legend('Location', 'southwest', 'FontSize', 7.5);

subplot(1, 3, 2);
plot(f_norm, psd_orig, 'k--', 'LineWidth', 1.8, 'DisplayName', 'Без клиппирования');
hold on;
for c_idx = 1:length(CR_list)
    plot(f_norm, psd_clip_only(c_idx, :), '-', 'Color', cols2(c_idx, :), ...
        'LineWidth', 1.3, 'DisplayName', sprintf('Clip CR=%.1f', CR_list(c_idx)));
end
plot(f_norm, psd_clip_filt(1, :), 'g-.', 'LineWidth', 1.5, ...
    'DisplayName', sprintf('Clip+Filt CR=%.1f', CR_list(1)));
grid on; xlim([-0.5 0.5]); ylim([-50 2]);
xlabel('f / F_s'); ylabel('Нормированная СПМ, дБ');
title('Энергетический спектр');
legend('Location', 'south', 'FontSize', 7.5);

subplot(1, 3, 3);
semilogy(EbN0_vec, max(ber_orig_t2, 1e-6), 'k-s', 'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'Без клиппирования');
hold on;
for c_idx = 1:length(CR_list)
    semilogy(EbN0_vec, max(ber_t2_cf(c_idx, :), 1e-6), '-o', 'Color', cols2(c_idx, :), ...
        'LineWidth', 1.4, 'MarkerSize', 4, 'DisplayName', sprintf('Clip+Filt CR=%.1f', CR_list(c_idx)));
end
grid on; xlim([0 16]); ylim([1e-5 1]);
xlabel('E_b / N_0, дБ'); ylabel('BER');
title('Помехоустойчивость (АБГШ)');
legend('Location', 'southwest', 'FontSize', 7.5);
sgtitle('Задание 2: Влияние уровня клиппирования (CR = A / \sigma_{rms})');

%% Задание 3: Влияние количества итераций клиппирования и фильтрации
fprintf('\n[3/5] Задание 3: Влияние числа итераций...\n');

CR_fixed    = 1.4;
A_fixed     = CR_fixed * A_rms_ref;
N_iter_list = [1, 2, 3, 5];

ccdf_iter_res = zeros(length(N_iter_list), length(z_dB));
psd_iter_res  = zeros(length(N_iter_list), length(f_norm));
ber_iter_res  = zeros(length(N_iter_list), length(EbN0_vec));

x_t3_co = clip_and_filter(x_base_t2, A_fixed, used_idx_def, 0);
ccdf_t3_co = mean(mag2db(peak2rms(x_t3_co)).' > z_dB, 1);
[psd_t3_co, ~] = calc_psd(x_t3_co(:, 1:N_sym_psd), Ncp, Nfft);
ber_t3_co = simulate_ofdm_ber(Nfft, used_idx_def, Ncp, pilot_step, M_mod, EbN0_vec, N_sym_ber, CR_fixed, 0);

for it_idx = 1:length(N_iter_list)
    n_it = N_iter_list(it_idx);
    x_it = clip_and_filter(x_base_t2, A_fixed, used_idx_def, n_it);
    ccdf_iter_res(it_idx, :) = mean(mag2db(peak2rms(x_it)).' > z_dB, 1);
    [psd_iter_res(it_idx, :), ~] = calc_psd(x_it(:, 1:N_sym_psd), Ncp, Nfft);
    ber_iter_res(it_idx, :) = simulate_ofdm_ber(Nfft, used_idx_def, Ncp, pilot_step, M_mod, EbN0_vec, N_sym_ber, CR_fixed, n_it);
    fprintf('  Итераций = %d: P(PAPR > 5 дБ) = %.4f, BER(14 дБ) = %.2e\n', ...
        n_it, ccdf_iter_res(it_idx, z_dB == 5), ber_iter_res(it_idx, EbN0_vec == 14));
end

figure('Name', 'Задание 3: Число итераций', 'Color', 'w', 'Position', [40, 60, 1380, 450]);
cols3 = lines(length(N_iter_list));

subplot(1, 3, 1);
semilogy(z_dB, max(ccdf_orig_t2, 1e-4), 'k--', 'LineWidth', 1.8, 'DisplayName', 'Без обработки');
hold on;
semilogy(z_dB, max(ccdf_t3_co, 1e-4), 'r-.', 'LineWidth', 1.6, 'DisplayName', 'Только клиппирование');
for it_idx = 1:length(N_iter_list)
    semilogy(z_dB, max(ccdf_iter_res(it_idx, :), 1e-4), '-o', 'Color', cols3(it_idx, :), ...
        'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', sprintf('Clip+Filter x%d', N_iter_list(it_idx)));
end
grid on; ylim([5e-4 1.1]); xlim([0 12]);
xlabel('Порог z, дБ'); ylabel('CCDF = P(PAPR > z)');
title('CCDF пик-фактора');
legend('Location', 'southwest', 'FontSize', 8);

subplot(1, 3, 2);
plot(f_norm, psd_orig, 'k--', 'LineWidth', 1.8, 'DisplayName', 'Без обработки');
hold on;
plot(f_norm, psd_t3_co, 'r-.', 'LineWidth', 1.5, 'DisplayName', 'Только клиппирование');
for it_idx = 1:length(N_iter_list)
    plot(f_norm, psd_iter_res(it_idx, :), '-', 'Color', cols3(it_idx, :), ...
        'LineWidth', 1.3, 'DisplayName', sprintf('Clip+Filter x%d', N_iter_list(it_idx)));
end
grid on; xlim([-0.5 0.5]); ylim([-50 2]);
xlabel('f / F_s'); ylabel('Нормированная СПМ, дБ');
title('Энергетический спектр');
legend('Location', 'south', 'FontSize', 8);

subplot(1, 3, 3);
semilogy(EbN0_vec, max(ber_orig_t2, 1e-6), 'k-s', 'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'Без обработки');
hold on;
semilogy(EbN0_vec, max(ber_t3_co, 1e-6), 'r--', 'LineWidth', 2.4, 'DisplayName', 'Только клиппирование');
for it_idx = 1:length(N_iter_list)
    semilogy(EbN0_vec, max(ber_iter_res(it_idx, :), 1e-6), '-o', 'Color', cols3(it_idx, :), ...
        'LineWidth', 1.3, 'MarkerSize', 4, 'DisplayName', sprintf('Clip+Filter x%d', N_iter_list(it_idx)));
end
grid on; xlim([0 16]); ylim([1e-5 1]);
xlabel('E_b / N_0, дБ'); ylabel('BER');
title('Помехоустойчивость (АБГШ)');
legend('Location', 'southwest', 'FontSize', 8);
sgtitle(sprintf('Задание 3: Влияние числа итераций клиппирования и фильтрации (CR = %.1f)', CR_fixed));

%% Задание 4: Влияние количества последовательностей в алгоритме SLM на CCDF
fprintf('\n[4/5] Задание 4: Алгоритм SLM...\n');

N_slm_list = [1, 2, 4, 8, 16, 32];
N_sym_slm  = 2500;
[X_base_slm, ~] = make_ofdm_grid(Nfft, N_used_def, N_sym_slm, M_mod);
ccdf_slm   = zeros(length(N_slm_list), length(z_dB));

for s_idx = 1:length(N_slm_list)
    papr_slm_dB = apply_slm(X_base_slm, Nfft, N_slm_list(s_idx));
    ccdf_slm(s_idx, :) = mean(papr_slm_dB > z_dB, 1);
    fprintf('  N_slm = %2d: медиана = %.2f дБ, P(PAPR > 8 дБ) = %.4f\n', ...
        N_slm_list(s_idx), median(papr_slm_dB), ccdf_slm(s_idx, z_dB == 8));
end

figure('Name', 'Задание 4: Алгоритм SLM', 'Color', 'w', 'Position', [80, 80, 720, 500]);
markers4 = {'k--s', '-o', '-^', '-d', '-v', '-p'};
for s_idx = 1:length(N_slm_list)
    lbl = sprintf('N_{slm} = %d', N_slm_list(s_idx));
    if N_slm_list(s_idx) == 1
        lbl = 'N_{slm} = 1 (без SLM)';
    end
    semilogy(z_dB, max(ccdf_slm(s_idx, :), 1e-4), markers4{s_idx}, ...
        'LineWidth', 1.6, 'DisplayName', lbl);
    hold on;
end
grid on; ylim([5e-4 1.1]); xlim([0 12]);
xlabel('Порог z, дБ'); ylabel('CCDF = P(PAPR > z)');
title(sprintf('Задание 4: Алгоритм SLM (N_{fft} = %d, N_{used} = %d)', Nfft, N_used_def));
legend('Location', 'southwest');

%% Задание 5: Влияние количества блоков в алгоритме PTS на CCDF
fprintf('\n[5/5] Задание 5: Алгоритм PTS...\n');

M_blocks_list = [1, 2, 4, 8];
N_sym_pts     = 1500;
[X_base_pts, ~] = make_ofdm_grid(Nfft, N_used_def, N_sym_pts, M_mod);
ccdf_pts      = zeros(length(M_blocks_list), length(z_dB));

for m_idx = 1:length(M_blocks_list)
    papr_pts_dB = apply_pts(X_base_pts, Nfft, used_idx_def, M_blocks_list(m_idx));
    ccdf_pts(m_idx, :) = mean(papr_pts_dB > z_dB, 1);
    fprintf('  M = %2d: медиана = %.2f дБ, P(PAPR > 8 дБ) = %.4f\n', ...
        M_blocks_list(m_idx), median(papr_pts_dB), ccdf_pts(m_idx, z_dB == 8));
end

figure('Name', 'Задание 5: Алгоритм PTS', 'Color', 'w', 'Position', [100, 100, 720, 500]);
markers5 = {'k--s', '-o', '-^', '-d'};
for m_idx = 1:length(M_blocks_list)
    lbl = sprintf('M = %d блоков', M_blocks_list(m_idx));
    if M_blocks_list(m_idx) == 1
        lbl = 'M = 1 (без PTS)';
    end
    semilogy(z_dB, max(ccdf_pts(m_idx, :), 1e-4), markers5{m_idx}, ...
        'LineWidth', 1.6, 'DisplayName', lbl);
    hold on;
end
grid on; ylim([5e-4 1.1]); xlim([0 12]);
xlabel('Порог z, дБ'); ylabel('CCDF = P(PAPR > z)');
title(sprintf('Задание 5: Алгоритм PTS (N_{fft} = %d, N_{used} = %d)', Nfft, N_used_def));
legend('Location', 'southwest');

fprintf('\nГотово!\n');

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

function [psd_dB, f_norm] = calc_psd(x_time, Ncp, Nfft)
    tx_stream = reshape([x_time(end - Ncp + 1 : end, :); x_time], [], 1);
    [pxx, f_norm] = pwelch(tx_stream, hann(Nfft), Nfft/2, Nfft, 1, 'centered');
    psd_dB = pow2db(pxx / max(pxx) + eps);
end

function x_out = clip_and_filter(x_in, A_thresh, used_idx, n_iter)
    Nfft = size(x_in, 1);
    x_out = x_in .* (A_thresh ./ max(A_thresh, abs(x_in)));

    for it = 1:n_iter
        if it > 1
            x_out = x_out .* (A_thresh ./ max(A_thresh, abs(x_out)));
        end
        X_tmp = fft(x_out, Nfft, 1) / sqrt(Nfft);
        X_filt = zeros(size(X_tmp));
        X_filt(used_idx, :) = X_tmp(used_idx, :);
        x_out = ifft(X_filt, Nfft, 1) * sqrt(Nfft);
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
    if M_blocks == 1
        papr_best_dB = mag2db(peak2rms(ifft(X_freq, Nfft, 1) * sqrt(Nfft))).';
        return;
    end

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
                                     EbN0_vec, N_sym, CR, n_iter)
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
    if isfinite(CR)
        x_time = clip_and_filter(x_time, CR * rms(x_time(:)), used_idx, n_iter);
    end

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
