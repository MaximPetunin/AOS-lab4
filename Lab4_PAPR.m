%% Лабораторная работа №4: Методы снижения пик-фактора OFDM сигналов
clear; clc; close all;
rng(42);

%% Общие параметры
Nfft        = 2048;         % Размер БПФ
z_dB        = 0:1:12;       % Пороги PAPR, дБ
M_mod       = 16;           % Модуляция 16-QAM
N_used_def  = 1200;         % Число ненулевых поднесущих
Ncp         = 256;          % Длина циклического префикса
N_real_papr = 10;           % Число реализаций для усреднения PAPR, CCDF и СПМ
N_sym_papr  = 500;          % Число OFDM-символов в одной реализации

%% Задание 1: Зависимость CCDF пик-фактора от количества ненулевых поднесущих
N_used_list = [16, 50, 2048];
ccdf_t1     = zeros(length(N_used_list), length(z_dB));

for r = 1:N_real_papr
    for i = 1:length(N_used_list)
        [X_freq, ~] = make_ofdm_grid(Nfft, N_used_list(i), N_sym_papr, M_mod);
        x_time = ifft(X_freq, Nfft, 1) * sqrt(Nfft);
        ccdf_t1(i, :) = ccdf_t1(i, :) + calc_ccdf(x_time, z_dB);
    end
end
ccdf_t1 = ccdf_t1 / N_real_papr;

figure('Name', 'Задание 1: CCDF и число поднесущих', 'Color', 'w', 'Position', [80, 80, 720, 500]);
markers1 = {'-o', '-s', '-d'};
for i = 1:length(N_used_list)
    y = ccdf_t1(i, :); y(y <= 0) = 1e-5;
    semilogy(z_dB, y, markers1{i}, 'LineWidth', 1.6, 'MarkerSize', 4.5, ...
        'DisplayName', sprintf('N_{used} = %d', N_used_list(i)));
    hold on;
end
grid on; ylim([1e-4 1]); xlim([0 12]);
xlabel('Порог z, дБ'); ylabel('CCDF = P(PAPR > z)');
title(sprintf('Задание 1: Зависимость CCDF от числа поднесущих (N_{fft} = %d)', Nfft));
legend('Location', 'southwest');

%% Задание 2: Влияние уровня клиппирования (без фильтрации) на CCDF, СПМ и помехоустойчивость
clip_cut_list = [50, 58, 66, 74]; % Доля срезаемой пиковой амплитуды, в %
[~, used_idx_def] = make_ofdm_grid(Nfft, N_used_def, 1, M_mod);

ccdf_t2    = zeros(length(clip_cut_list), length(z_dB));
psd_t2_sum = zeros(length(clip_cut_list), Nfft);
peak_ref   = 0;

for r = 1:N_real_papr
    [X_base, ~] = make_ofdm_grid(Nfft, N_used_def, N_sym_papr, M_mod);
    x_base      = ifft(X_base, Nfft, 1) * sqrt(Nfft);
    A_peak      = max(abs(x_base(:)));
    peak_ref    = peak_ref + A_peak / sqrt(mean(abs(x_base(:)).^2));

    for c_idx = 1:length(clip_cut_list)
        A_thresh = (1 - clip_cut_list(c_idx) / 100) * A_peak;
        x_co     = x_base .* min(1, A_thresh ./ max(abs(x_base), realmin));

        ccdf_t2(c_idx, :)    = ccdf_t2(c_idx, :) + calc_ccdf(x_co, z_dB);
        [pxx_co, f_norm]     = calc_psd(x_co, Ncp, Nfft);
        psd_t2_sum(c_idx, :) = psd_t2_sum(c_idx, :) + pxx_co;
    end
end
peak_ref  = peak_ref / N_real_papr;
ccdf_t2   = ccdf_t2 / N_real_papr;
psd_t2_dB = 10 * log10(psd_t2_sum / N_real_papr);

EbN0_vec   = 0:2:16;
EbN0_th    = 0:0.5:16;
ber_theory = berawgn(EbN0_th, 'qam', M_mod);
N_real_ber = 10;
N_sym_ber  = 200;
ber_t2     = zeros(length(clip_cut_list), length(EbN0_vec));

for c_idx = 1:length(clip_cut_list)
    clip_ratio = (1 - clip_cut_list(c_idx) / 100) * peak_ref;
    ber_t2(c_idx, :) = simulate_ofdm_ber(Nfft, used_idx_def, M_mod, ...
        EbN0_vec, N_real_ber, N_sym_ber, clip_ratio, 0);
end

figure('Name', 'Задание 2: Уровень клиппирования', 'Color', 'w', 'Position', [40, 60, 1380, 450]);
cols2 = lines(length(clip_cut_list));

subplot(1, 3, 1);
for c_idx = 1:length(clip_cut_list)
    y = ccdf_t2(c_idx, :); y(y <= 0) = 1e-5;
    semilogy(z_dB, y, '-o', 'Color', cols2(c_idx, :), 'LineWidth', 1.6, ...
        'MarkerSize', 4, 'DisplayName', sprintf('Срез %d%%', clip_cut_list(c_idx)));
    hold on;
end
grid on; ylim([1e-4 1]); xlim([0 12]);
xlabel('Порог z, дБ'); ylabel('CCDF = P(PAPR > z)');
title('CCDF пик-фактора');
legend('Location', 'northeast', 'FontSize', 8);

subplot(1, 3, 2);
for c_idx = 1:length(clip_cut_list)
    plot(f_norm, psd_t2_dB(c_idx, :), '-', 'Color', cols2(c_idx, :), ...
        'LineWidth', 1.4, 'DisplayName', sprintf('Срез %d%%', clip_cut_list(c_idx)));
    hold on;
end
grid on; xlim([-0.5 0.5]); ylim([-45 2]);
xlabel('f / F_s'); ylabel('СПМ, дБ');
title('Энергетический спектр');
legend('Location', 'south', 'FontSize', 8);

subplot(1, 3, 3);
semilogy(EbN0_th, ber_theory, 'k--', 'LineWidth', 1.8, 'DisplayName', sprintf('Теория (%d-QAM)', M_mod));
hold on;
for c_idx = 1:length(clip_cut_list)
    ber_plot = ber_t2(c_idx, :); ber_plot(ber_plot <= 0) = NaN;
    semilogy(EbN0_vec, ber_plot, '-o', 'Color', cols2(c_idx, :), 'LineWidth', 1.5, ...
        'MarkerSize', 4, 'DisplayName', sprintf('Срез %d%%', clip_cut_list(c_idx)));
end
grid on; xlim([0 16]); ylim([1e-6 1]);
xlabel('E_b / N_0, дБ'); ylabel('BER');
title('Помехоустойчивость (АБГШ)');
legend('Location', 'southwest', 'FontSize', 8);
sgtitle('Задание 2: Влияние уровня клиппирования без фильтрации (доля срезания пика)');

%% Задание 3: Влияние количества итераций клиппирования и фильтрации
clip_cut_fixed   = 50;                 % Срезаем 50% от пиковой амплитуды
clip_ratio_fixed = (1 - clip_cut_fixed / 100) * peak_ref;
N_iter_list      = [1, 2, 3, 5];

ccdf_iter_res   = zeros(length(N_iter_list), length(z_dB));
psd_t3_clip_sum = zeros(1, Nfft);
psd_t3_x1_sum   = zeros(1, Nfft);
psd_t3_x5_sum   = zeros(1, Nfft);
ber_iter_res    = zeros(length(N_iter_list), length(EbN0_vec));

for r = 1:N_real_papr
    [X_base, ~] = make_ofdm_grid(Nfft, N_used_def, N_sym_papr, M_mod);
    x_base      = ifft(X_base, Nfft, 1) * sqrt(Nfft);

    for it_idx = 1:length(N_iter_list)
        n_it = N_iter_list(it_idx);
        [x_it, x_bf] = clip_and_filter(x_base, clip_ratio_fixed, used_idx_def, n_it);
        ccdf_iter_res(it_idx, :) = ccdf_iter_res(it_idx, :) + calc_ccdf(x_it, z_dB);

        if n_it == 1
            [pxx_bf, ~]     = calc_psd(x_bf, Ncp, Nfft);
            psd_t3_clip_sum = psd_t3_clip_sum + pxx_bf;
            [pxx_af, ~]     = calc_psd(x_it, Ncp, Nfft);
            psd_t3_x1_sum   = psd_t3_x1_sum + pxx_af;
        elseif n_it == 5
            [pxx_af, ~]   = calc_psd(x_it, Ncp, Nfft);
            psd_t3_x5_sum = psd_t3_x5_sum + pxx_af;
        end
    end
end
ccdf_iter_res  = ccdf_iter_res / N_real_papr;
psd_t3_clip_dB = 10 * log10(psd_t3_clip_sum / N_real_papr);
psd_t3_x1_dB   = 10 * log10(psd_t3_x1_sum / N_real_papr);
psd_t3_x5_dB   = 10 * log10(psd_t3_x5_sum / N_real_papr);

for it_idx = 1:length(N_iter_list)
    ber_iter_res(it_idx, :) = simulate_ofdm_ber(Nfft, used_idx_def, M_mod, ...
        EbN0_vec, N_real_ber, N_sym_ber, clip_ratio_fixed, N_iter_list(it_idx));
end

figure('Name', 'Задание 3: Число итераций', 'Color', 'w', 'Position', [40, 60, 1380, 450]);
cols3 = lines(length(N_iter_list));

subplot(1, 3, 1);
for it_idx = 1:length(N_iter_list)
    y = ccdf_iter_res(it_idx, :); y(y <= 0) = 1e-5;
    semilogy(z_dB, y, '-o', 'Color', cols3(it_idx, :), 'LineWidth', 1.5, ...
        'MarkerSize', 4, 'DisplayName', sprintf('Clip+Filter x%d', N_iter_list(it_idx)));
    hold on;
end
grid on; ylim([1e-4 1]); xlim([0 12]);
xlabel('Порог z, дБ'); ylabel('CCDF = P(PAPR > z)');
title('CCDF пик-фактора');
legend('Location', 'southwest', 'FontSize', 8);

ax_psd3 = subplot(1, 3, 2);
plot(f_norm, psd_t3_clip_dB, '-', 'Color', [0.85, 0.33, 0.10], ...
    'LineWidth', 1.4, 'DisplayName', 'Только клиппирование');
hold on;
plot(f_norm, psd_t3_x1_dB, '-', 'Color', cols3(1, :), ...
    'LineWidth', 1.7, 'DisplayName', 'Clip+Filter x1');
plot(f_norm, psd_t3_x5_dB, '--', 'Color', cols3(end, :), ...
    'LineWidth', 1.6, 'DisplayName', 'Clip+Filter x5');
grid on; xlim([-0.5 0.5]); ylim([-45 2]);
xlabel('f / F_s'); ylabel('СПМ, дБ');
title('Энергетический спектр');
legend('Location', 'south', 'FontSize', 7.5);

pos_psd3 = get(ax_psd3, 'Position');
ax_inset = axes('Position', [pos_psd3(1) + 0.24 * pos_psd3(3), pos_psd3(2) + 0.34 * pos_psd3(4), ...
                             0.52 * pos_psd3(3), 0.34 * pos_psd3(4)]);
box on; hold on; grid on;
zoom_mask = f_norm >= 0.4 & f_norm <= 0.5;
plot(f_norm(zoom_mask), psd_t3_x1_dB(zoom_mask), '-', 'Color', cols3(1, :), 'LineWidth', 1.4);
plot(f_norm(zoom_mask), psd_t3_x5_dB(zoom_mask), '--', 'Color', cols3(end, :), 'LineWidth', 1.4);
xlim([0.4 0.5]);
y_zmin = min([psd_t3_x1_dB(zoom_mask), psd_t3_x5_dB(zoom_mask)]);
y_zmax = max([psd_t3_x1_dB(zoom_mask), psd_t3_x5_dB(zoom_mask)]);
ylim([y_zmin - 0.15, y_zmax + 0.15]);
set(ax_inset, 'FontSize', 7);
title(ax_inset, 'Внеполосная область (0.4..0.5)', 'FontSize', 7.5);

subplot(1, 3, 3);
semilogy(EbN0_th, ber_theory, 'k--', 'LineWidth', 1.8, 'DisplayName', sprintf('Теория (%d-QAM)', M_mod));
hold on;
for it_idx = 1:length(N_iter_list)
    ber_plot = ber_iter_res(it_idx, :); ber_plot(ber_plot <= 0) = NaN;
    semilogy(EbN0_vec, ber_plot, '-o', 'Color', cols3(it_idx, :), 'LineWidth', 1.4, ...
        'MarkerSize', 4, 'DisplayName', sprintf('Clip+Filter x%d', N_iter_list(it_idx)));
end
grid on; xlim([0 16]); ylim([1e-6 1]);
xlabel('E_b / N_0, дБ'); ylabel('BER');
title('Помехоустойчивость (АБГШ)');
legend('Location', 'southwest', 'FontSize', 8);
sgtitle(sprintf('Задание 3: Влияние числа итераций клиппирования и фильтрации (срез %d%%)', clip_cut_fixed));

%% Задание 4: Влияние количества последовательностей в алгоритме SLM на CCDF
N_slm_list = [2, 8, 32];
ccdf_slm   = zeros(length(N_slm_list), length(z_dB));

for r = 1:N_real_papr
    [X_base_slm, ~] = make_ofdm_grid(Nfft, N_used_def, N_sym_papr, M_mod);
    for s_idx = 1:length(N_slm_list)
        x_slm = apply_slm(X_base_slm, Nfft, N_slm_list(s_idx));
        ccdf_slm(s_idx, :) = ccdf_slm(s_idx, :) + calc_ccdf(x_slm, z_dB);
    end
end
ccdf_slm = ccdf_slm / N_real_papr;

figure('Name', 'Задание 4: Алгоритм SLM', 'Color', 'w', 'Position', [80, 80, 720, 500]);
markers4 = {'-o', '-d', '-p'};
for s_idx = 1:length(N_slm_list)
    y = ccdf_slm(s_idx, :); y(y <= 0) = 1e-5;
    semilogy(z_dB, y, markers4{s_idx}, 'LineWidth', 1.6, 'MarkerSize', 4.5, ...
        'DisplayName', sprintf('N_{slm} = %d', N_slm_list(s_idx)));
    hold on;
end
grid on; ylim([1e-4 1]); xlim([0 12]);
xlabel('Порог z, дБ'); ylabel('CCDF = P(PAPR > z)');
title(sprintf('Задание 4: Алгоритм SLM (N_{fft} = %d, N_{used} = %d)', Nfft, N_used_def));
legend('Location', 'southwest');

%% Задание 5: Влияние количества блоков в алгоритме PTS на CCDF
M_blocks_list = [2, 4, 8];
ccdf_pts      = zeros(length(M_blocks_list), length(z_dB));

for r = 1:N_real_papr
    [X_base_pts, ~] = make_ofdm_grid(Nfft, N_used_def, N_sym_papr, M_mod);
    for m_idx = 1:length(M_blocks_list)
        x_pts = apply_pts(X_base_pts, Nfft, used_idx_def, M_blocks_list(m_idx));
        ccdf_pts(m_idx, :) = ccdf_pts(m_idx, :) + calc_ccdf(x_pts, z_dB);
    end
end
ccdf_pts = ccdf_pts / N_real_papr;

figure('Name', 'Задание 5: Алгоритм PTS', 'Color', 'w', 'Position', [100, 100, 720, 500]);
markers5 = {'-o', '-^', '-d'};
for m_idx = 1:length(M_blocks_list)
    y = ccdf_pts(m_idx, :); y(y <= 0) = 1e-5;
    semilogy(z_dB, y, markers5{m_idx}, 'LineWidth', 1.6, 'MarkerSize', 4.5, ...
        'DisplayName', sprintf('M = %d блоков', M_blocks_list(m_idx)));
    hold on;
end
grid on; ylim([1e-4 1]); xlim([0 12]);
xlabel('Порог z, дБ'); ylabel('CCDF = P(PAPR > z)');
title(sprintf('Задание 5: Алгоритм PTS (N_{fft} = %d, N_{used} = %d)', Nfft, N_used_def));
legend('Location', 'southwest');

%% Локальные функции

function [X_freq, used_idx] = make_ofdm_grid(Nfft, N_used, N_sym, M_mod)
    if N_used >= Nfft
        used_idx = (1:Nfft).';
    else
        half_u   = floor(N_used / 2);
        used_idx = [2 : half_u + 1, (Nfft - half_u + 1) : Nfft].';
    end
    X_freq = zeros(Nfft, N_sym);
    X_freq(used_idx, :) = qammod(randi([0 M_mod-1], length(used_idx), N_sym), M_mod, 'UnitAveragePower', true);
end

function papr_lin = calc_papr(x_time)
    P_inst   = abs(x_time).^2;
    P_avg    = mean(P_inst, 1);
    papr_lin = max(P_inst ./ P_avg, [], 1);
end

function ccdf = calc_ccdf(x_time, z_dB)
    papr_dB = 10 * log10(calc_papr(x_time)).';
    ccdf    = mean(papr_dB > z_dB, 1);
end

function [pxx, f_norm] = calc_psd(x_time, Ncp, Nfft)
    tx_stream = reshape([x_time(end - Ncp + 1 : end, :); x_time], [], 1);
    [pxx, f_norm] = pwelch(tx_stream, Nfft, [], Nfft, 1, 'centered');
    pxx = pxx.';
end

function [x_out, x_before_filter] = clip_and_filter(x_in, clip_ratio, used_idx, n_iter)
    Nfft     = size(x_in, 1);
    A_thresh = clip_ratio * sqrt(mean(abs(x_in).^2, 1));
    x_out    = x_in;

    for it = 1:max(1, n_iter)
        x_out           = x_out .* min(1, A_thresh ./ max(abs(x_out), realmin));
        x_before_filter = x_out;

        if n_iter > 0
            X_tmp               = fft(x_out, Nfft, 1) / sqrt(Nfft);
            X_filt              = zeros(size(X_tmp));
            X_filt(used_idx, :) = X_tmp(used_idx, :);
            x_out               = ifft(X_filt, Nfft, 1) * sqrt(Nfft);
        end
    end
end

function x_best = apply_slm(X_freq, Nfft, N_slm)
    N_sym     = size(X_freq, 2);
    x_best    = ifft(X_freq, Nfft, 1) * sqrt(Nfft);
    best_papr = calc_papr(x_best);

    for u = 2:N_slm
        phase     = 2 * randi([0 1], Nfft, 1) - 1;
        x_cand    = ifft(X_freq .* phase, Nfft, 1) * sqrt(Nfft);
        cand_papr = calc_papr(x_cand);

        mask = cand_papr < best_papr;
        best_papr(mask) = cand_papr(mask);
        x_best(:, mask) = x_cand(:, mask);
    end
end

function x_best = apply_pts(X_freq, Nfft, used_idx, M_blocks)
    N_sym    = size(X_freq, 2);
    edges    = round(linspace(1, length(used_idx) + 1, M_blocks + 1));
    num_comb = 2^(M_blocks - 1);
    B_mat    = [ones(num_comb, 1), 2 * (dec2bin(0:num_comb-1, M_blocks-1) - '0') - 1];

    x_parts = zeros(Nfft, N_sym, M_blocks);
    for m = 1:M_blocks
        X_part = zeros(Nfft, N_sym);
        idx_m  = used_idx(edges(m) : edges(m+1)-1);
        X_part(idx_m, :) = X_freq(idx_m, :);
        x_parts(:, :, m) = ifft(X_part, Nfft, 1) * sqrt(Nfft);
    end

    x_best    = zeros(Nfft, N_sym);
    best_papr = inf(1, N_sym);
    for c = 1:num_comb
        x_cand = x_parts(:, :, 1);
        for m = 2:M_blocks
            x_cand = x_cand + B_mat(c, m) * x_parts(:, :, m);
        end
        cand_papr = calc_papr(x_cand);

        mask = cand_papr < best_papr;
        best_papr(mask) = cand_papr(mask);
        x_best(:, mask) = x_cand(:, mask);
    end
end

function ber_vec = simulate_ofdm_ber(Nfft, used_idx, M_mod, EbN0_vec, N_real, N_sym, clip_ratio, n_iter)
    k_bits  = log2(M_mod);
    N_u     = length(used_idx);
    ber_vec = zeros(1, length(EbN0_vec));

    for idx = 1:length(EbN0_vec)
        EbN0_lin = 10^(EbN0_vec(idx) / 10);
        N0       = 1 / (k_bits * EbN0_lin);
        ber_sum  = 0;

        for r = 1:N_real
            tx_bits = randi([0 1], N_u * k_bits, N_sym);
            X_freq  = zeros(Nfft, N_sym);
            X_freq(used_idx, :) = qammod(tx_bits, M_mod, 'InputType', 'bit', 'UnitAveragePower', true);

            x_time      = ifft(X_freq, Nfft, 1) * sqrt(Nfft);
            [x_time, ~] = clip_and_filter(x_time, clip_ratio, used_idx, n_iter);

            %АБГШ
            noise   = sqrt(N0 / 2) * (randn(size(x_time)) + 1i * randn(size(x_time)));
            rx_time = x_time + noise;

            Y_freq  = fft(rx_time, Nfft, 1) / sqrt(Nfft);
            rx_bits = qamdemod(Y_freq(used_idx, :), M_mod, 'OutputType', 'bit', 'UnitAveragePower', true);

            ber_sum = ber_sum + mean(tx_bits ~= rx_bits, 'all');
        end

        ber_vec(idx) = ber_sum / N_real;
    end
end
