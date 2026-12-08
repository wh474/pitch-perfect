%OPEN_LOOP_ANALYSIS  Open-loop analysis of the Pitch Perfect pitch models.
%   Run from this folder:  matlab -batch "open_loop_analysis"
%   Loads model_params.m, then for every model:
%     transfer function (hand/closed-form vs tf(ss)), poles/zeros, mode table,
%     1 deg elevator step response, Bode plot with margins.
%   Also draws the open-loop block diagram with a turbulence input d.
%   Writes figures/*.png, results/tables.md and results/matlab_results.json
%   (the JSON is read by verify.py only for the final comparison).
%   No controller or closed-loop design is done here.

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
cd(here);
figdir = fullfile(here, 'figures');  if ~exist(figdir, 'dir'), mkdir(figdir); end
resdir = fullfile(here, 'results');  if ~exist(resdir, 'dir'), mkdir(resdir); end
set(groot, 'defaultFigureVisible', 'off');
set(groot, 'defaultAxesFontSize', 11);
try   % R2025a+ defaults to the desktop (possibly dark) theme; force light for print
    set(groot, 'defaultFigureTheme', 'light');
catch
end

models = model_params();
de_step = pi/180;                       % 1 deg elevator step, in rad
w_check = [0.01 0.1 1 10];              % rad/s, for verify.py
TOL_TF  = 1e-6;                         % check 1 tolerance (relative)

ver_rows = {};                          % verification table rows
tbl = {};                               % markdown text for results/tables.md
out = struct();

for k = 1:numel(models)
    M = models(k);
    tag = M.short;
    fprintf('\n================ %s ================\n', M.name);
    sys = ss(M.A, M.B, M.C, M.D);
    G   = tf(sys);
    [num, den] = tfdata(G, 'v');
    n = size(M.A, 1);
    num = [zeros(1, n+1-numel(num)), num];

    %% ---------- Check 1: transfer-function coefficients ----------
    % (a) independent closed form valid for any SISO (A,B,C,D=0):
    %     det(sI-A+BC) = det(sI-A) * (1 + C (sI-A)^-1 B)
    %  => numerator = poly(A-BC) - poly(A), denominator = poly(A)
    den_det = poly(M.A);
    num_det = poly(M.A - M.B*M.C) - den_det + M.D*den_det;
    [e1n, e1d] = coef_err(num_det, den_det, num, den);
    ver_rows(end+1, :) = {sprintf('1 (%s) G(s) via det formula vs tf(ss)', tag), ...
        sprintf('rel. err < %.0e', TOL_TF), sprintf('num %.2e, den %.2e', e1n, e1d), ...
        pf(max(e1n, e1d) < TOL_TF)};

    if strcmp(tag, 'ctms3')
        % (b) Hand/symbolic derivation for A=[a11 a12 0; a21 a22 0; 0 a32 0],
        %     B=[b1; b2; 0], C=[0 0 1]  (see report.md for the algebra):
        %   G(s) = a32*(b2*s + a21*b1 - a11*b2) /
        %          ( s*(s^2 - (a11+a22) s + a11 a22 - a12 a21) )
        a = M.A; b = M.B;
        num_hand = [0 0 a(3,2)*b(2), a(3,2)*(a(2,1)*b(1) - a(1,1)*b(2))];
        den_hand = [1, -(a(1,1)+a(2,2)), a(1,1)*a(2,2) - a(1,2)*a(2,1), 0];
        [e2n, e2d] = coef_err(num_hand, den_hand, num, den);
        ver_rows(end+1, :) = {'1 (ctms3) hand-derived G(s) vs tf(ss)', ...
            sprintf('rel. err < %.0e', TOL_TF), sprintf('num %.2e, den %.2e', e2n, e2d), ...
            pf(max(e2n, e2d) < TOL_TF)};
        % Compare with the rounded coefficients CTMS prints (info only).
        ctms_num = [0 0 1.151 0.1774];  ctms_den = [1 0.739 0.921 0];
        [e3n, e3d] = coef_err(ctms_num, ctms_den, num, den);
        fprintf('Hand num: [%s]\nHand den: [%s]\n', num2str(num_hand, 10), num2str(den_hand, 10));
        fprintf('CTMS printed TF (3-4 sig. fig.) vs ours: num %.2e, den %.2e rel. err\n', e3n, e3d);
        out.(tag).num_hand = num_hand;  out.(tag).den_hand = den_hand;
        out.(tag).ctms_printed_err = [e3n e3d];
        % Inference check on the 56.7 factor (2*U0/cbar for the 747 condition)
        p747 = models(2).params;
        fprintf('2*U0/cbar (747, Etkin) = %.4f   vs CTMS a32 = %.1f\n', 2*p747.U0/p747.cbar, a(3,2));
        out.(tag).twoU0_over_cbar = 2*p747.U0/p747.cbar;
    end

    %% ---------- Check 2: eig(A) vs pole(G); zeros; cancellations ----------
    ev = eig(M.A);
    pG = pole(G);
    zG = zero(G);
    Gmin = minreal(G, 1e-8);
    ncancel = numel(pole(G)) - numel(pole(Gmin));
    e2 = match_err(ev, pG);
    ver_rows(end+1, :) = {sprintf('2 (%s) eig(A) vs pole(G)', tag), ...
        'equal, no cancellations', sprintf('max |diff| %.2e; %d cancelled', e2, ncancel), ...
        pf(e2 < 1e-8 && ncancel == 0)};
    fprintf('Poles:\n'); disp(ev);
    fprintf('Zeros:\n'); disp(zG);

    %% ---------- Check 3: wn, zeta by hand from quadratic factors vs damp ----------
    [wn_d, z_d, p_d] = damp(sys);
    modes = struct('p', {}, 'wn', {}, 'zeta', {}, 'quad', {});
    r = roots(den);                              % roots of the char. polynomial
    r = r(imag(r) > 0 | abs(r) < 1e-12 | (imag(r) == 0)); % one of each pair + reals
    for i = 1:numel(r)
        if abs(imag(r(i))) > 0
            % quadratic factor s^2 + c1 s + c0 from the conjugate pair
            c1 = -2*real(r(i));  c0 = abs(r(i))^2;
            wn = sqrt(c0);  ze = c1/(2*wn);
        elseif abs(r(i)) < 1e-10
            c1 = 0; c0 = 0; wn = 0; ze = NaN;     % pure integrator s
        else
            c1 = -r(i); c0 = 0; wn = abs(r(i)); ze = 1;
        end
        modes(end+1) = struct('p', r(i), 'wn', wn, 'zeta', ze, 'quad', [1 c1 c0]); %#ok<SAGROW>
    end
    % compare against damp()
    e3w = 0; e3z = 0;
    for i = 1:numel(modes)
        [~, j] = min(abs(p_d - modes(i).p));
        e3w = max(e3w, abs(modes(i).wn - wn_d(j)) / max(1, wn_d(j)));
        if ~isnan(modes(i).zeta)
            e3z = max(e3z, abs(modes(i).zeta - z_d(j)));
        end
    end
    ver_rows(end+1, :) = {sprintf('3 (%s) hand wn, zeta vs damp()', tag), ...
        'diff < 1e-9', sprintf('wn %.1e, zeta %.1e', e3w, e3z), pf(max(e3w, e3z) < 1e-9)};

    % Mode labelling from eigenvectors (normalised as in Etkin / MIT 16.333)
    [V, Dv] = eig(M.A);  evv = diag(Dv);
    osc = modes(arrayfun(@(s) imag(s.p) > 0, modes));
    [~, ord] = sort([osc.wn], 'descend');    osc = osc(ord);
    mode_tbl = {};
    for i = 1:numel(osc)
        [~, j] = min(abs(evv - osc(i).p));
        v = V(:, j);
        if any(strcmp(M.speed_states, {'uw', 'ualpha'}))
            pp = M.params;
            if strcmp(M.speed_states, 'uw')   % states u, w, q, theta: alpha = w/U0
                vn = [v(1)/pp.U0; v(2)/pp.U0; v(3); v(4)];
            else                     % states u, alpha, q, theta
                vn = [v(1)/pp.U0; v(2); v(3); v(4)];
            end
            vn = vn / vn(4);
            vlab = sprintf('|u/U0|=%.3f, |alpha|=%.3f, |theta|=1', abs(vn(1)), abs(vn(2)));
            ratio_u = abs(vn(1));  ratio_a = abs(vn(2));
            if ratio_u > ratio_a, lab = 'Phugoid'; else, lab = 'Short period'; end
        elseif strcmp(M.speed_states, 'w')        % short-period approx: [w, q, theta]
            vn = v / v(3);
            vlab = sprintf('|alpha|=%.3f, |theta|=1 (u = 0 by assumption)', abs(vn(1))/M.params.U0);
            lab = 'Short period';
        elseif strcmp(M.speed_states, 'u')        % phugoid approx: [u, theta]
            vn = v / v(2);
            vlab = sprintf('|u/U0|=%.3f, |theta|=1 (w, q quasi-steady)', abs(vn(1))/M.params.U0);
            lab = 'Phugoid';
        else
            vn = v / v(3);
            vlab = sprintf('|alpha|=%.3f, |q_hat|=%.4f, |theta|=1', abs(vn(1)), abs(vn(2)));
            lab = 'Short period';
        end
        wd = osc(i).wn*sqrt(1 - osc(i).zeta^2);
        T  = 2*pi/wd;
        thalf = log(2)/(osc(i).zeta*osc(i).wn);
        mode_tbl(end+1, :) = {lab, osc(i).p, osc(i).quad, osc(i).wn, osc(i).zeta, wd, T, thalf, vlab}; %#ok<SAGROW>
        % Check 6: sanity ranges
        if strcmp(lab, 'Short period')
            okw = osc(i).wn >= 1 && osc(i).wn <= 5;  okz = osc(i).zeta >= 0.3 && osc(i).zeta <= 0.8;
            ver_rows(end+1, :) = {sprintf('6 (%s) short period in range', tag), ...
                'wn 1-5 rad/s, zeta 0.3-0.8', sprintf('wn %.4f, zeta %.4f', osc(i).wn, osc(i).zeta), ...
                pf_flag(okw && okz)};
        else
            okT = T >= 30 && T <= 120;  okz = osc(i).zeta < 0.2;
            ver_rows(end+1, :) = {sprintf('6 (%s) phugoid in range', tag), ...
                'T 30-120 s, zeta < 0.2', sprintf('T %.2f s, zeta %.4f', T, osc(i).zeta), ...
                pf_flag(okT && okz)};
        end
    end
    has_integrator = any(abs(ev) < 1e-10);

    %% ---------- Step response to a 1 deg elevator step ----------
    if has_integrator
        tf_end = 60;
    else
        tf_end = 600;
    end
    t = linspace(0, tf_end, 6001)';
    y = step(sys*de_step, t);                    % theta [rad]
    % direction check (check 5a)
    [~, i1] = min(abs(t - 2));
    dir_ok = sign(y(i1)) == M.de_sign;
    ver_rows(end+1, :) = {sprintf('5a (%s) theta direction for +1 deg', tag), ...
        sprintf('sign %+d (%s)', M.de_sign, ifelse(M.de_sign > 0, 'nose up', 'nose down')), ...
        sprintf('theta(2 s) = %+.4f deg', y(i1)*180/pi), pf(dir_ok)};
    % long-time behaviour (check 5b)
    if has_integrator
        % theta -> ramp with slope de * lim_{s->0} s G(s) = de * num(end)/den(end-1)
        slope_pred = de_step * num(end) / den(end-1);            % rad/s
        tl = (0:0.01:400)';  yl = step(sys*de_step, tl);
        idx = tl >= 300;  pfit = polyfit(tl(idx), yl(idx), 1);
        e5 = abs(pfit(1) - slope_pred) / abs(slope_pred);
        ver_rows(end+1, :) = {sprintf('5b (%s) ramp slope vs pole at 0', tag), ...
            sprintf('%.6f deg/s', slope_pred*180/pi), ...
            sprintf('%.6f deg/s (rel. err %.1e)', pfit(1)*180/pi, e5), pf(e5 < 1e-4)};
        out.(tag).ramp_slope_deg_s = slope_pred*180/pi;
        out.(tag).ramp_slope_fit_deg_s = pfit(1)*180/pi;
        ss_text = 'none (pure integrator: theta ramps)';
    else
        % stable: final value theorem theta_ss = G(0)*de
        th_ss = dcgain(G) * de_step;
        tl = (0:0.1:6000)';  yl = step(sys*de_step, tl);
        e5 = abs(yl(end) - th_ss) / abs(th_ss);
        ver_rows(end+1, :) = {sprintf('5b (%s) final value theorem', tag), ...
            sprintf('theta_ss = G(0)*1deg = %.5f deg', th_ss*180/pi), ...
            sprintf('theta(6000 s) = %.5f deg (rel. err %.1e)', yl(end)*180/pi, e5), pf(e5 < 1e-4)};
        out.(tag).theta_ss_deg = th_ss*180/pi;
        out.(tag).theta_6000_deg = yl(end)*180/pi;
        ss_text = sprintf('%.4f deg', th_ss*180/pi);
    end
    S = stepinfo(y, t);
    out.(tag).theta_2s_deg = y(i1)*180/pi;
    [ymin, imn] = min(y);  [ymax, imx] = max(y);
    out.(tag).theta_min_deg = ymin*180/pi;  out.(tag).t_min = t(imn);
    out.(tag).theta_max_deg = ymax*180/pi;  out.(tag).t_max = t(imx);

    % ---- step-response figure ----
    f = newfig([100 100 900 420]);
    if has_integrator
        subplot(1, 2, 1);
        plot(t, y*180/pi, 'b-', 'LineWidth', 1.6); hold on; grid on;
        plot(t, de_step*180/pi*ones(size(t)), 'k--', 'LineWidth', 1);
        xlim([0 10]);
        xlabel('Time t [s]'); ylabel('Pitch angle \theta [deg]');
        title('First 10 s');
        legend('\theta(t)', '\delta_e = 1 deg step', 'Location', 'northwest');
        subplot(1, 2, 2);
        plot(t, y*180/pi, 'b-', 'LineWidth', 1.6); hold on; grid on;
        plot(t, out.(tag).ramp_slope_deg_s*t + (pfit(2))*180/pi, 'r--', 'LineWidth', 1.2);
        xlabel('Time t [s]'); ylabel('Pitch angle \theta [deg]');
        title('0-60 s: ramp, no steady state');
        legend('\theta(t)', sprintf('asymptote, slope %.3f deg/s', out.(tag).ramp_slope_deg_s), ...
            'Location', 'northwest');
    else
        subplot(1, 2, 1);
        plot(t, y*180/pi, 'b-', 'LineWidth', 1.6); hold on; grid on;
        xlim([0 20]);
        xlabel('Time t [s]'); ylabel('Pitch angle \theta [deg]');
        if strcmp(M.speed_states, 'u'), title('0-20 s: initial response (no short period in this model)'); else, title('0-20 s: short-period transient'); end
        legend('\theta(t)', 'Location', 'southwest');
        subplot(1, 2, 2);
        plot(t, y*180/pi, 'b-', 'LineWidth', 1.6); hold on; grid on;
        plot(t, out.(tag).theta_ss_deg*ones(size(t)), 'r--', 'LineWidth', 1.2);
        xlabel('Time t [s]'); ylabel('Pitch angle \theta [deg]');
        title('0-600 s: phugoid oscillation');
        legend('\theta(t)', sprintf('final value %.3f deg', out.(tag).theta_ss_deg), 'Location', 'southeast');
    end
    sgtitle(sprintf('%s: response to a +1 deg elevator step', M.name), 'FontWeight', 'bold');
    exportgraphics(f, fullfile(figdir, sprintf('%s_step.png', tag)), 'Resolution', 200); close(f);

    %% ---------- Pole-zero map ----------
    f = newfig([100 100 900 420]);
    for sp = 1:2
        subplot(1, 2, sp);
        plot(real(ev), imag(ev), 'bx', 'MarkerSize', 12, 'LineWidth', 2); hold on; grid on;
        if ~isempty(zG)
            plot(real(zG), imag(zG), 'ro', 'MarkerSize', 10, 'LineWidth', 1.8);
        end
        xline(0, 'k:'); yline(0, 'k:');
        xlabel('Real axis \sigma [rad/s]'); ylabel('Imaginary axis j\omega [rad/s]');
        if sp == 1
            title('Full view');
            ax = max(abs([ev; zG])) * 1.25;
            axis([-ax ax/3 -ax ax]);
        else
            title('Zoom near origin');
            axis([-0.08 0.04 -0.1 0.1]);
        end
        if isempty(zG), legend('Poles', 'Location', 'best');
        else,           legend('Poles', 'Zeros', 'Location', 'best'); end
    end
    sgtitle(sprintf('%s: pole-zero map of \\Theta/\\Delta_e', M.name), 'FontWeight', 'bold');
    exportgraphics(f, fullfile(figdir, sprintf('%s_pzmap.png', tag)), 'Resolution', 200); close(f);

    %% ---------- Bode with margins ----------
    % Margins of G as published, and of the nose-up-positive plant
    % Gn = de_sign*G (for the 747, Gn = -G = Theta/(-Delta_e)). A negative
    % DC gain puts the low-frequency phase at +/-180 deg, so margin(G) on
    % the TED-positive 747 reports a meaningless crossing near w = 0; the
    % Bode plot therefore shows Gn, the form a unity-feedback loop would use.
    [Gm, Pm, Wcg, Wcp] = margin(G);
    Gn = M.de_sign * G;
    [Gm_n, Pm_n, Wcg_n, Wcp_n] = margin(Gn);
    wb = logspace(-3, 2, 3000);
    [mag, ph] = bode(Gn, wb);  mag = squeeze(mag);  ph = squeeze(ph);
    if M.de_sign > 0
        gname = 'G(j\omega)';  pname = '\Theta/\Delta_e';
    else
        gname = '-G(j\omega)'; pname = '\Theta/(-\Delta_e), nose-up positive';
    end
    f = newfig([100 100 800 650]);
    subplot(2, 1, 1);
    semilogx(wb, 20*log10(mag), 'b-', 'LineWidth', 1.6); hold on; grid on;
    yline(0, 'k--');
    if isfinite(Wcp_n), plot(Wcp_n, 0, 'ro', 'MarkerFaceColor', 'r'); end
    if isfinite(Wcg_n), plot(Wcg_n, -20*log10(Gm_n), 'ms', 'MarkerFaceColor', 'm'); end
    ylabel(sprintf('Magnitude |%s| [dB]', gname));
    title(sprintf('%s: Bode plot of %s [rad/rad]', M.name, pname), 'FontSize', 10);
    lg = {sprintf('|%s|', gname), '0 dB'};
    if isfinite(Wcp_n), lg{end+1} = sprintf('gain crossover %.3f rad/s', Wcp_n); end
    if isfinite(Wcg_n), lg{end+1} = sprintf('phase crossover %.3f rad/s', Wcg_n); end
    legend(lg, 'Location', 'southwest');
    subplot(2, 1, 2);
    semilogx(wb, ph, 'b-', 'LineWidth', 1.6); hold on; grid on;
    yline(-180, 'k--');
    if isfinite(Wcp_n), plot(Wcp_n, interp1(wb, ph, Wcp_n), 'ro', 'MarkerFaceColor', 'r'); end
    if isfinite(Wcg_n), plot(Wcg_n, interp1(wb, ph, Wcg_n), 'ms', 'MarkerFaceColor', 'm'); end
    xlabel('Frequency \omega [rad/s]'); ylabel(sprintf('Phase \\angle%s [deg]', gname));
    title(sprintf('Gain margin = %s, phase margin = %s at %.3f rad/s', ...
        gm_str(Gm_n), pm_str(Pm_n), Wcp_n), 'FontWeight', 'normal', 'FontSize', 10);
    lgp = {sprintf('\\angle%s', gname), '-180 deg'};
    if isfinite(Wcp_n), lgp{end+1} = 'phase at gain crossover'; end
    legend(lgp, 'Location', 'southwest');
    exportgraphics(f, fullfile(figdir, sprintf('%s_bode.png', tag)), 'Resolution', 200); close(f);

    %% ---------- values for verify.py ----------
    H = squeeze(freqresp(G, w_check));
    out.(tag).name = M.name;
    out.(tag).A = M.A;  out.(tag).B = M.B;  out.(tag).C = M.C;
    out.(tag).num = num;  out.(tag).den = den;
    out.(tag).poles_re = real(ev);  out.(tag).poles_im = imag(ev);
    out.(tag).zeros_re = real(zG);  out.(tag).zeros_im = imag(zG);
    out.(tag).damp_p_re = real(p_d);  out.(tag).damp_p_im = imag(p_d);
    out.(tag).damp_wn = wn_d;  out.(tag).damp_zeta = z_d;
    out.(tag).w_check = w_check;
    out.(tag).mag = abs(H).';  out.(tag).phase_deg = angle(H).'*180/pi;
    out.(tag).margins = struct('Gm', Gm, 'Pm', Pm, 'Wcg', Wcg, 'Wcp', Wcp, ...
                               'Gm_n', Gm_n, 'Pm_n', Pm_n, 'Wcg_n', Wcg_n, 'Wcp_n', Wcp_n);
    out.(tag).dcgain = dcgain(G);
    out.(tag).stepinfo = S;

    %% ---------- tables text ----------
    tbl{end+1} = sprintf('## %s\n', M.name);
    tbl{end+1} = sprintf('Source: %s  \nCondition: %s\n', M.source, M.cond);
    tbl{end+1} = sprintf('G(s) numerator   (s^%d..s^0): %s', n, mat2str(num, 10));
    tbl{end+1} = sprintf('G(s) denominator (s^%d..s^0): %s\n', n, mat2str(den, 10));
    tbl{end+1} = sprintf('Poles: %s  ', strjoin(arrayfun(@cstr, ev, 'UniformOutput', false), ', '));
    tbl{end+1} = sprintf('Zeros: %s\n', strjoin(arrayfun(@cstr, zG, 'UniformOutput', false), ', '));
    tbl{end+1} = '| Mode | Poles | Quadratic factor | wn [rad/s] | zeta | wd [rad/s] | Period [s] | t_half [s] | Eigenvector |';
    tbl{end+1} = '|---|---|---|---|---|---|---|---|---|';
    for i = 1:size(mode_tbl, 1)
        q = mode_tbl{i, 3};
        tbl{end+1} = sprintf('| %s | %s | s^2 + %.6g s + %.6g | %.5f | %.5f | %.5f | %.3f | %.3f | %s |', ...
            mode_tbl{i, 1}, cstr(mode_tbl{i, 2}), q(2), q(3), mode_tbl{i, 4}, mode_tbl{i, 5}, ...
            mode_tbl{i, 6}, mode_tbl{i, 7}, mode_tbl{i, 8}, mode_tbl{i, 9}); %#ok<SAGROW>
    end
    if has_integrator
        tbl{end+1} = '| Pitch-attitude integrator | 0 | s | 0 | - | - | - | - | theta = integral of pitch rate |';
    end
    tbl{end+1} = sprintf('\nSteady-state theta for 1 deg step: %s  ', ss_text);
    tbl{end+1} = sprintf('Margins (as published sign): GM = %s at %.4f rad/s, PM = %s at %.4f rad/s  ', ...
        gm_str(Gm), Wcg, pm_str(Pm), Wcp);
    tbl{end+1} = sprintf('Margins (nose-up-positive sign): GM = %s at %.4f rad/s, PM = %s at %.4f rad/s\n', ...
        gm_str(Gm_n), Wcg_n, pm_str(Pm_n), Wcp_n);
    fprintf('%s\n', strjoin(tbl(end-8:end), newline));
end

%% ---------- Source reproduction & units checks (check 7) ----------
% The MIT file lists the eigenvalues it obtained from the same data:
ref = [-3.2889e-3 + 6.7202e-2i; -3.7168e-1 + 8.8692e-1i];
evb = eig(models(2).A);  evb = evb(imag(evb) > 0);
e7 = match_err(ref, evb) ./ 1;
rel7 = max(abs(sort(abs(ref)) - sort(abs(evb))) ./ sort(abs(ref)));
ver_rows(end+1, :) = {'7 (b747) eigenvalues vs source listing (5 sig. fig.)', ...
    'rel. err < 1e-4', sprintf('max |diff| %.1e, rel %.1e', e7, rel7), pf(rel7 < 1e-4)};
p747 = models(2).params;
ver_rows(end+1, :) = {'7 (b747) U0 metric vs English branch', '774 ft/s = 235.9 m/s', ...
    sprintf('774*0.3048 = %.3f m/s', 774*0.3048), pf(abs(774*0.3048 - p747.U0) < 0.05)};
ver_rows(end+1, :) = {'7 (ctms3) a32 = 2U0/cbar (q is dimensionless)', '56.7', ...
    sprintf('%.3f', 2*p747.U0/p747.cbar), pf(abs(2*p747.U0/p747.cbar - 56.7) < 0.05)};
% 737 (NASA CR-4268): printed matrices are in ft and DEGREES
i737 = find(strcmp({models.short}, 'b737'));
if ~isempty(i737)
    p7 = models(i737).params;
    gcos = p7.g*cosd(p7.alpha0_deg);                     % theta0 = alpha0 (gamma ~ 0)
    e7a = abs(-models(i737).A(1,4) - gcos)/gcos;         % A in rad: dU/dtheta = -g cos(theta0)
    ver_rows(end+1, :) = {'7 (b737) -A(1,4) [rad] = g cos(theta0) => printed angles in deg', ...
        sprintf('%.4f ft/s^2', gcos), sprintf('%.4f ft/s^2 (rel %.1e)', -models(i737).A(1,4), e7a), pf(e7a < 1e-4)};
    e7b = abs(-p7.A52_printed*57.3 - p7.U0)/p7.U0;      % H-dot = V (theta - alpha)/57.3
    ver_rows(end+1, :) = {'7 (b737) -A(5,2)*57.3 = V_TAS (printed H row)', ...
        sprintf('%.2f ft/s', p7.U0), sprintf('%.2f ft/s (rel %.1e)', -p7.A52_printed*57.3, e7b), pf(e7b < 1e-4)};
    Gdeg = tf(ss(p7.Adeg, p7.Bdeg, [0 0 0 1], 0));
    Grad = tf(ss(models(i737).A, models(i737).B, models(i737).C, 0));
    e7c = norm(squeeze(freqresp(Gdeg - Grad, w_check))) / norm(squeeze(freqresp(Grad, w_check)));
    ver_rows(end+1, :) = {'7 (b737) G(jw) printed deg model = converted rad model', ...
        'rel. diff < 1e-12', sprintf('%.1e', e7c), pf(e7c < 1e-12)};
end
% Team 737-800 (L. Chen): SI model, flight condition must match ISA
i738 = find(strcmp({models.short}, 'b738'));
if ~isempty(i738)
    p8 = models(i738).params;
    T  = 288.15 - 0.0065*p8.h;                          % ISA troposphere [K]
    a  = sqrt(1.4*287.05*T);                            % speed of sound [m/s]
    rhoISA = 1.225*(T/288.15)^(9.80665/(0.0065*287.05) - 1);
    e8a = abs(p8.Mach*a - p8.U0)/p8.U0;
    ver_rows(end+1, :) = {'7 (b738) U0 = Mach * a_ISA(h)', sprintf('%.2f m/s', p8.Mach*a), ...
        sprintf('%.2f m/s (rel %.1e)', p8.U0, e8a), pf(e8a < 1e-3)};
    e8b = abs(rhoISA - p8.rho)/rhoISA;
    ver_rows(end+1, :) = {'7 (b738) rho = rho_ISA(h)', sprintf('%.4f kg/m^3', rhoISA), ...
        sprintf('%.4f kg/m^3 (rel %.1e)', p8.rho, e8b), pf(e8b < 1e-3)};
    e8c = abs(-models(i738).A(1,4) - p8.g)/p8.g;        % stability axes, theta0 = 0
    ver_rows(end+1, :) = {'7 (b738) -A(1,4) = g (SI, angles in rad)', sprintf('%.2f m/s^2', p8.g), ...
        sprintf('%.2f m/s^2', -models(i738).A(1,4)), pf(e8c < 1e-12)};
    e8d = abs(models(i738).A(2,3) - p8.U0)/p8.U0;
    ver_rows(end+1, :) = {'7 (b738) A(2,3) = U0 (w-dot = ... + U0 q)', sprintf('%.1f m/s', p8.U0), ...
        sprintf('%.1f m/s', models(i738).A(2,3)), pf(e8d < 1e-12)};
end

%% ---------- Reduced-order approximations of the team model ----------
iF = find(strcmp({models.short}, 'b738'));
iS = find(strcmp({models.short}, 'b738sp'));
iP = find(strcmp({models.short}, 'b738ph'));
if ~isempty(iF) && ~isempty(iS) && ~isempty(iP)
    F = models(iF);  U0 = F.params.U0;  g = F.params.g;
    Af = F.A;  Bf = F.B;
    Xu = Af(1,1);  Zu = Af(2,1);  Zw = Af(2,2);  Mw = Af(3,2);  Mq = Af(3,3);
    pf_full = eig(Af);  pf_full = pf_full(imag(pf_full) > 0);
    [~, k] = sort(abs(pf_full), 'descend');  pf_full = pf_full(k);   % [SP; PH]
    sp_full = pf_full(1);  ph_full = pf_full(2);

    % (a) short-period approximation: closed form from the [w, q] block
    wn_spc = sqrt(Zw*Mq - U0*Mw);  z_spc = -(Zw + Mq)/(2*wn_spc);
    ps = eig(models(iS).A);  ps = ps(imag(ps) > 0);
    eR1 = max(abs([abs(ps) - wn_spc, -real(ps)/abs(ps) - z_spc]));
    ver_rows(end+1, :) = {'R1 (b738sp) eig = closed form wn^2 = ZwMq - U0Mw, 2z wn = -(Zw+Mq)', ...
        sprintf('wn %.5f, z %.5f', wn_spc, z_spc), sprintf('diff %.1e', eR1), pf(eR1 < 1e-12)};

    % (b) phugoid approximation (quasi-steady short period) and Nelson's form
    pp_ = eig(models(iP).A);  pp_ = pp_(imag(pp_) > 0);
    dc_full = dcgain(tf(ss(Af, Bf, F.C, 0)));
    dc_ph   = dcgain(tf(ss(models(iP).A, models(iP).B, models(iP).C, 0)));
    eR2 = abs(dc_ph - dc_full)/abs(dc_full);
    ver_rows(end+1, :) = {'R2 (b738ph) DC gain = full model (quasi-steady reduction)', ...
        sprintf('%.5f', dc_full), sprintf('%.5f (rel %.1e)', dc_ph, eR2), pf(eR2 < 1e-10)};
    An = [Xu, -g; -Zu/U0, 0];                        % Nelson: alpha const, no moment eq.
    wn_pn = sqrt(-g*Zu/U0);  z_pn = -Xu/(2*wn_pn);
    pn = eig(An);  pn = pn(imag(pn) > 0);
    eR3 = max(abs([abs(pn) - wn_pn, -real(pn)/abs(pn) - z_pn]));
    ver_rows(end+1, :) = {'R3 Nelson phugoid eig = sqrt(-g Zu/U0), -Xu/(2wp)', ...
        sprintf('wn %.5f, z %.5f', wn_pn, z_pn), sprintf('diff %.1e', eR3), pf(eR3 < 1e-12)};
    Bn = [0; -Bf(2)/U0];                             % elevator only through Z_de
    dc_n = [0 1]*(-An\Bn);
    ver_rows(end+1, :) = {'R4 Nelson phugoid as elevator model: wrong DC gain (documented)', ...
        sprintf('sign opposite to full (%.3f)', dc_full), sprintf('%.4f', dc_n), ...
        pf(sign(dc_n) ~= sign(dc_full))};

    % (c) plain Lanchester estimate (no drag, no compressibility)
    wn_L = sqrt(2)*g/U0;
    AL = [0, -g; 2*g/U0^2, 0];  pL = eig(AL);
    eR5 = abs(max(imag(pL)) - wn_L)/wn_L;
    ver_rows(end+1, :) = {'R5 Lanchester: eig([0 -g; 2g/U0^2 0]) = sqrt(2) g/U0', ...
        sprintf('%.5f rad/s', wn_L), sprintf('rel %.1e', eR5), pf(eR5 < 1e-12)};

    % accuracy table (info)
    rows = { 'Full 4-state team model',            abs(sp_full), -real(sp_full)/abs(sp_full), abs(ph_full), -real(ph_full)/abs(ph_full), dc_full;
             'Short-period approximation (model)', abs(ps), -real(ps)/abs(ps), NaN, NaN, NaN;
             'Short-period closed form',           wn_spc, z_spc, NaN, NaN, NaN;
             'Phugoid approximation (model)',      NaN, NaN, abs(pp_), -real(pp_)/abs(pp_), dc_ph;
             'Nelson phugoid closed form',         NaN, NaN, wn_pn, z_pn, dc_n;
             'Lanchester estimate',                NaN, NaN, wn_L, 0, NaN };
    tbl{end+1} = sprintf('\n## Reduced-order approximations (737-800 team model)\n');
    tbl{end+1} = '| Model | SP wn [rad/s] | SP zeta | PH wn [rad/s] | PH zeta | PH period [s] | G(0) | SP wn err | PH wn err |';
    tbl{end+1} = '|---|---|---|---|---|---|---|---|---|';
    red = struct();
    for r = 1:size(rows, 1)
        [nm, w1, z1, w2, z2, dc] = rows{r, :};
        Tp = 2*pi/(w2*sqrt(1 - z2^2));
        tbl{end+1} = sprintf('| %s | %s | %s | %s | %s | %s | %s | %s | %s |', nm, fmtnum(w1, '%.5f'), ...
            fmtnum(z1, '%.4f'), fmtnum(w2, '%.5f'), fmtnum(z2, '%.4f'), fmtnum(Tp, '%.1f'), fmtnum(dc, '%.4f'), ...
            fmtnum(100*(w1/abs(sp_full) - 1), '%+.2f%%'), fmtnum(100*(w2/abs(ph_full) - 1), '%+.1f%%')); %#ok<SAGROW>
        red.(sprintf('r%d', r)) = struct('name', nm, 'sp_wn', w1, 'sp_z', z1, 'ph_wn', w2, 'ph_z', z2, 'dc', dc);
    end
    out.reduced = red;
    fprintf('%s\n', strjoin(tbl(end-8:end), newline));

    % comparison figure
    f = newfig([100 100 1500 460]);
    t1 = linspace(0, 20, 2001)';
    y1 = step(ss(Af, Bf, F.C, 0)*de_step, t1);
    y1s = step(ss(models(iS).A, models(iS).B, models(iS).C, 0)*de_step, t1);
    subplot(1, 3, 1);
    plot(t1, y1*180/pi, 'b-', 'LineWidth', 1.6); hold on; grid on;
    plot(t1, y1s*180/pi, 'r--', 'LineWidth', 1.6);
    xlabel('Time t [s]'); ylabel('Pitch angle \theta [deg]');
    title('Short-period approximation, 0-20 s');
    legend('Full 4-state', 'Short-period approx. (u = 0)', 'Location', 'southwest');
    t2 = linspace(0, 600, 6001)';
    y2 = step(ss(Af, Bf, F.C, 0)*de_step, t2);
    y2p = step(ss(models(iP).A, models(iP).B, models(iP).C, 0)*de_step, t2);
    subplot(1, 3, 2);
    plot(t2, y2*180/pi, 'b-', 'LineWidth', 1.4); hold on; grid on;
    plot(t2, y2p*180/pi, 'r--', 'LineWidth', 1.4);
    xlabel('Time t [s]'); ylabel('Pitch angle \theta [deg]');
    title('Phugoid approximation, 0-600 s');
    legend('Full 4-state', 'Phugoid approx. (w, q quasi-steady)', 'Location', 'southeast');
    subplot(1, 3, 3);
    plot(real(ph_full), imag(ph_full), 'bx', 'MarkerSize', 12, 'LineWidth', 2); hold on; grid on;
    plot(real(pp_), imag(pp_), 'r+', 'MarkerSize', 12, 'LineWidth', 2);
    plot(real(pn), imag(pn), 'mo', 'MarkerSize', 10, 'LineWidth', 1.6);
    plot(0, wn_L, 'kd', 'MarkerSize', 10, 'LineWidth', 1.6, 'MarkerFaceColor', 'y');
    xline(0, 'k:');
    xlim([-0.006 0.002]);  ylim([0.05 0.09]);
    xlabel('Real axis \sigma [rad/s]'); ylabel('Imaginary axis j\omega [rad/s]');
    title('Phugoid pole (upper half-plane)');
    legend('Full 4-state', 'Phugoid approx. model', 'Nelson \alpha = const', ...
        'Lanchester \surd2 g/U_0', 'Location', 'southwest');
    sgtitle('737-800 team model: reduced-order approximations vs full model (+1 deg elevator step)', ...
        'FontWeight', 'bold');
    exportgraphics(f, fullfile(figdir, 'reduced_models.png'), 'Resolution', 200); close(f);
end

%% ---------- Block diagram ----------
% Caption uses the official team model when present, else the CTMS baseline
iBD = find(strcmp({models.short}, 'b738'));
if isempty(iBD), iBD = 1; end
draw_block_diagram(fullfile(figdir, 'block_diagram.png'), models(iBD));

%% ---------- Write tables and JSON ----------
fid = fopen(fullfile(resdir, 'tables.md'), 'w');
fprintf(fid, '# Open-loop analysis tables (generated by open_loop_analysis.m)\n\n');
fprintf(fid, '%s\n', strjoin(tbl, newline));
fprintf(fid, '\n## MATLAB verification checks\n\n| Check | Expected | Actual | Pass/Fail |\n|---|---|---|---|\n');
for i = 1:size(ver_rows, 1)
    fprintf(fid, '| %s | %s | %s | %s |\n', ver_rows{i, :});
end
fclose(fid);
fid = fopen(fullfile(resdir, 'matlab_results.json'), 'w');
fprintf(fid, '%s', jsonencode(out, 'PrettyPrint', true));
fclose(fid);

fprintf('\n===== Verification (MATLAB) =====\n');
for i = 1:size(ver_rows, 1)
    fprintf('%-55s | %-32s | %-45s | %s\n', ver_rows{i, :});
end
fprintf('\nDone. Figures in %s\n', figdir);

%% ======================= local functions =======================
function [en, ed] = coef_err(nh, dh, nm, dm)
% Relative error per coefficient after normalising both to a monic denominator.
nh = nh / dh(1);  dh = dh / dh(1);  nm = nm / dm(1);  dm = dm / dm(1);
en = rel_vec(nh, nm);  ed = rel_vec(dh, dm);
end

function e = rel_vec(a, b)
% Max relative error per coefficient; coefficients that are structurally
% zero (|b| < 1e-12*max|b|) are compared in absolute terms against max|b|.
scale = max(abs(b));
e = 0;
for i = 1:numel(b)
    if abs(b(i)) > 1e-12*scale
        e = max(e, abs(a(i) - b(i)) / abs(b(i)));
    else
        e = max(e, abs(a(i) - b(i)) / scale);
    end
end
end

function e = match_err(a, b)
% Largest distance after nearest-neighbour matching of two root sets.
e = 0;  b = b(:);
for i = 1:numel(a)
    [d, j] = min(abs(b - a(i)));
    e = max(e, d);  b(j) = [];
end
end

function f = newfig(pos)
% White-background figure regardless of the MATLAB desktop theme.
f = figure('Position', pos, 'Color', 'w');
try, theme(f, 'light'); catch, end
end

function s = pf(ok)
if ok, s = 'Pass'; else, s = 'FAIL'; end
end

function s = pf_flag(ok)
if ok, s = 'Pass'; else, s = 'FLAG'; end
end

function s = ifelse(c, a, b)
if c, s = a; else, s = b; end
end

function s = cstr(z)
if abs(imag(z)) < 1e-14
    s = sprintf('%.6g', real(z));
else
    s = sprintf('%.6g %s %.6gj', real(z), char(43 + 2*(imag(z) < 0)), abs(imag(z)));
end
end

function s = gm_str(g)
if isinf(g), s = 'Inf'; else, s = sprintf('%.2f dB', 20*log10(g)); end
end

function s = pm_str(p)
if isinf(p), s = 'Inf'; else, s = sprintf('%.2f deg', p); end
end

function draw_block_diagram(fname, M)
f = newfig([100 100 1000 360]);
ax = axes('Position', [0 0 1 1]); hold(ax, 'on'); axis(ax, [0 10 0 4]); axis(ax, 'off');
lw = 1.8;
arrow = @(x1, y1, x2, y2) quiver(ax, x1, y1, x2-x1, y2-y1, 0, 'k', 'LineWidth', lw, 'MaxHeadSize', 0.6/ max(abs(x2-x1)+abs(y2-y1), 0.5));
% input
text(ax, 0.2, 2.35, '\delta_e(s)', 'FontSize', 14);
text(ax, 0.2, 1.7, {'elevator command', '[rad]'}, 'FontSize', 9);
arrow(0.3, 2, 3.25, 2);
% summing junction
th = linspace(0, 2*pi, 100);
plot(ax, 3.5 + 0.25*cos(th), 2 + 0.25*sin(th), 'k', 'LineWidth', lw);
text(ax, 3.5, 2, '\Sigma', 'FontSize', 13, 'HorizontalAlignment', 'center');
text(ax, 3.05, 2.3, '+', 'FontSize', 14);  text(ax, 3.6, 2.6, '+', 'FontSize', 14);
% disturbance
text(ax, 3.5, 3.75, 'd(s): turbulence (equivalent elevator disturbance) [rad]', ...
    'FontSize', 11, 'HorizontalAlignment', 'center');
arrow(3.5, 3.5, 3.5, 2.25);
% plant block
arrow(3.75, 2, 5.0, 2);
text(ax, 4.0, 2.3, 'u = \delta_e + d', 'FontSize', 10);
rectangle(ax, 'Position', [5.0 1.2 2.6 1.6], 'LineWidth', lw);
text(ax, 6.3, 2.35, 'G(s) = \Theta(s)/\Delta_e(s)', 'FontSize', 12, 'HorizontalAlignment', 'center');
text(ax, 6.3, 1.75, 'aircraft pitch dynamics', 'FontSize', 9, 'HorizontalAlignment', 'center');
% output
arrow(7.6, 2, 9.4, 2);
text(ax, 8.2, 2.35, '\theta(s)', 'FontSize', 14);
text(ax, 8.0, 1.7, {'pitch angle [rad]'}, 'FontSize', 9);
[nG, dG] = tfdata(tf(ss(M.A, M.B, M.C, M.D)), 'v');
text(ax, 5, 0.55, sprintf('%s:  G(s) = %s', ...
    regexprep(M.name, '^\d-state |\s*\(.*\)', ''), poly_ratio_str(nG, dG)), ...
    'FontSize', 10, 'HorizontalAlignment', 'center', 'Interpreter', 'none');
title(ax, 'Open-loop block diagram: elevator to pitch angle, with turbulence input');
text(ax, 5, 3.98, '', 'FontSize', 1);
exportgraphics(f, fname, 'Resolution', 200); close(f);
end

function s = poly_ratio_str(n, d)
% '(a s^2 + b s + c) / (s^4 + ...)' with 4 significant figures
s = ['(' poly_str(n) ') / (' poly_str(d) ')'];
end

function s = poly_str(p)
p(abs(p) < 1e-12*max(abs(p))) = 0;
k = find(p ~= 0, 1);  p = p(k:end);  n = numel(p) - 1;  s = '';
for i = 1:numel(p)
    c = p(i);  e = n - i + 1;
    if c == 0, continue; end
    if isempty(s), sg = ''; if c < 0, sg = '-'; end
    else, sg = ' + '; if c < 0, sg = ' - '; end, end
    mag = sprintf('%.4g', abs(c));
    if e > 0 && abs(abs(c) - 1) < 1e-12, mag = ''; end
    if e == 0, v = ''; elseif e == 1, v = 's'; else, v = sprintf('s^%d', e); end
    s = [s sg mag v]; %#ok<AGROW>
end
end

function s = fmtnum(x, fmt)
% Number to text, '-' for NaN (table helper)
if isnan(x), s = '-'; else, s = sprintf(fmt, x); end
end
