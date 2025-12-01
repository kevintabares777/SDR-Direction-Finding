% direction_df_precision_FIXED_AGC.m
% ==============================================================
% Direction Finding 4×RTL-SDR — Modo PRECISIÓN EXTENDIDA vFixed
% - Corrección angular fija: N=90, E=0, O=180, S=270
% - AGC seguro robusto (evita crash de tuner gain)
% - Doble EMA, anti-multipath, SNR-weighting
% - Suavizado angular adaptativo + Savitzky-Golay opcional
% ==============================================================

clear; clc; close all;

%% ---------------------- CONFIG ------------------------------
fc = 433.92e6;
fs = 250e3;
Ns = 2048;

dirs = ["Norte","Este","Oeste","Sur"];
ang_deg = [90 0 180 270];
ang = deg2rad(ang_deg);

alpha = 0.15;
alpha2 = 0.03;

minDB = -80;
maxDB = -10;

Nblocks = 6;
compr = 0.55;
pauseTime = 0.05;

beta_ang = 0.20;
dominance_limit = 2.8;
jitterDeadZone = 1.5;
snr_cap = 200;

% Lista oficial de ganancias soportadas por RTL-SDR
valid_gains = [0, 1.4, 2.7, 3.7, 7.7, 8.7, 12.5, 14.4, 15.7, 16.6, ...
               19.7, 20.7, 22.9, 25.4, 28.0, 29.7, 32.8, 33.8, 36.4, ...
               37.2, 38.6, 40.2, 42.1, 43.4, 43.9, 44.5, 48.0, 49.6];

chooseSafeGain = @(g) valid_gains(find(valid_gains < g, 1, 'last'));

gain = [28 28 28 28];
gain_step = 3;
min_gain = 0;
max_gain = 49;
clipThreshold = 0.97;

use_sgolay = exist('sgolayfilt','file') == 2;
sg_win = 11;
sg_poly = 3;

autoRecal = true;
recal_interval = 180;
recal_alpha = 0.02;
lastRecalT = tic;

verbose = true;

%% ---------------------- DETECCIÓN SDR ------------------------
devs = sdrinfo;
if numel(devs) < 4
    error("Se requieren 4 RTL-SDR. Detectados: %d", numel(devs));
end
devs = devs(1:4);

serials = strings(1,4);
address = strings(1,4);

fprintf("=== SDR DETECTADOS ===\n");
for k = 1:4
    d = devs(k);

    if isfield(d,"SerialNumber")
        serials(k) = string(d.SerialNumber);
    elseif isfield(d,"Serial")
        serials(k) = string(d.Serial);
    elseif isfield(d,"SerialNum")
        serials(k) = string(d.SerialNum);
    else
        serials(k) = "NO_SERIAL";
    end

    if isfield(d,"RadioAddress")
        address(k) = string(d.RadioAddress);
    elseif isfield(d,"DeviceAddress")
        address(k) = string(d.DeviceAddress);
    elseif isfield(d,"Address")
        address(k) = string(d.Address);
    else
        address(k) = string(k-1);
    end

    fprintf("SDR %d  Dirección: %-6s | Serial: %s | Addr: %s\n", ...
        k, dirs(k), serials(k), address(k));
end

%% ---------------------- CREAR RECEPTORES ---------------------
rx = cell(1,4);
for k = 1:4
    rx{k} = comm.SDRRTLReceiver( ...
        "RadioAddress", address(k), ...
        "CenterFrequency", fc, ...
        "SampleRate", fs, ...
        "TunerGain", gain(k), ...
        "EnableTunerAGC", false, ...
        "SamplesPerFrame", Ns, ...
        "OutputDataType", "double");
end

%% ---------------------- CALIBRACIÓN INICIAL ------------------
fprintf("\n=== CALIBRACIÓN (3s) ===\n");
Pcal = zeros(4,60);
for f = 1:60
    for k = 1:4
        [y,len] = rx{k}();
        if len>0
            Pcal(k,f) = mean(abs(y).^2);
        else
            Pcal(k,f) = NaN;
        end
    end
    pause(0.05);
end

Pcal_mean = mean(Pcal,2,'omitnan');
PdB_cal = 10*log10(Pcal_mean + eps);

ref = max(PdB_cal);
offset_dB = ref - PdB_cal;
offset_lin = 10.^(offset_dB/10);

for k = 1:4
    fprintf("  %-6s | %.2f dB\n", dirs(k), PdB_cal(k));
end

%% ---------------------- GRAFICA ------------------------------
figure("Name","DF Precision EXTENDED fixed","Color","w");
ax = polaraxes;
ax.ThetaZeroLocation='right';
ax.ThetaDir='clockwise';
rlim([0 1]);
hold on;

fle = gobjects(1,4);
for k = 1:4
    fle(k) = polarplot([ang(k) ang(k)], [0 0.05], "LineWidth",3);
end
f_est = polarplot([0 0],[0 0.9],"LineWidth",4,"Color",[1 0 0]);

%% ---------------------- INICIALIZACIONES ---------------------
Ps_fast = ones(1,4);
Ps_slow = ones(1,4);
Ps = ones(1,4);
th_prev = 90;
first = true;

gain_pending = false(1,4);
clip_per_channel = false(1,4);

angle_hist = [];

fprintf("\n=== INICIANDO MODO PRECISIÓN EXTENDIDA ===\n");
startT = tic;

%% ---------------------- LOOP PRINCIPAL -----------------------
while ishandle(ax)

    %% ----- ACUMULAR BLOQUES -----
    Ptemp = zeros(1,4);
    clip_flag = false;
    clip_per_channel(:) = false;

    for b = 1:Nblocks
        for k = 1:4
            [y,len] = rx{k}();
            if len == 0, continue; end

            if max(abs(y)) > clipThreshold
                clip_flag = true;
                clip_per_channel(k) = true;
            end

            Ptemp(k) = Ptemp(k) + mean(abs(y).^2);
        end
        pause(0.01);
    end

    Praw = (Ptemp / Nblocks) .* offset_lin.';

    %% ----- AGC seguro: marcar canales -----
    if clip_flag
        gain_pending = gain_pending | clip_per_channel;
        if verbose
            fprintf("\n⚠ Clipping: ");
            disp(find(clip_per_channel));
        end
    end

    %% ----- Anti-multipath -----
    maxP = max(Praw);
    minP = max(min(Praw), eps);
    ratio = maxP/minP;

    if ratio < 1.25
        Praw = Praw .^ 0.45;
    elseif ratio < dominance_limit
        Praw = Praw .^ 0.75;
    else
        Praw = Praw .^ 0.9;
    end

    %% ----- Doble EMA -----
    Ps_fast = alpha * Praw + (1-alpha)*Ps_fast;
    Ps_slow = alpha2 * Praw + (1-alpha2)*Ps_slow;
    Ps = 0.65 * Ps_fast + 0.35 * Ps_slow;

    PdB = 10*log10(Ps + eps);

    %% ----- Weighting por SNR -----
    noise_est = median(Ps);
    snr_lin = Ps./(noise_est+eps);
    snr_lin = min(snr_lin, snr_cap);

    R = (PdB - minDB)/(maxDB-minDB);
    R = min(max(R,0),1).^compr;

    W = R.*(snr_lin./(sum(snr_lin)+eps));
    w = W / sum(W);

    %% ----- Estimador circular -----
    x = sum(w .* cos(ang));
    y = sum(w .* sin(ang));

    th_rad = atan2(y,x);
    th_deg = mod(rad2deg(th_rad),360);

    %% ----- Anti-jitter -----
    delta = abs(th_deg - th_prev);
    if delta > 180, delta = 360-delta; end
    if delta < jitterDeadZone
        th_deg = th_prev;
    end

    %% ----- Filtro adaptativo -----
    stability = 1 - (std(Ps)/(mean(Ps)+eps));
    stability = min(max(stability,0),1);

    beta_dyn = 0.03 + 0.27*stability;

    if ~first
        u_prev = [cosd(th_prev), sind(th_prev)];
        u_new = [cosd(th_deg),  sind(th_deg)];
        u = (1-beta_dyn)*u_prev + beta_dyn*u_new;
        th_deg = mod(rad2deg(atan2(u(2),u(1))),360);
    else
        first = false;
    end

    %% ----- Savitzky-Golay -----
    angle_hist(end+1) = th_deg;
    if numel(angle_hist) > 201
        angle_hist = angle_hist(end-200:end);
    end

    if use_sgolay && numel(angle_hist)>=sg_win
        th_deg = sgolayfilt(angle_hist, sg_poly, sg_win);
        th_deg = th_deg(end);
    end

    %% ----- Actualizar gráfica -----
    for k = 1:4
        set(fle(k),"ThetaData",[ang(k) ang(k)],"RData",[0 w(k)*0.95]);
    end

    set(f_est,"ThetaData",[deg2rad(th_deg) deg2rad(th_deg)],"RData",[0 0.9]);

    %% ----- Diagnóstico -----
    if verbose
        fprintf("\nPdB: N=%.2f | E=%.2f | O=%.2f | S=%.2f\n",PdB(1),PdB(2),PdB(3),PdB(4));
        fprintf("Est: %.2f° | beta=%.3f | stab=%.3f\n", th_deg, beta_dyn, stability);
    end

    drawnow;

    %% ===== AGC ROBUSTO — SIN QUE ROMPA EL DRIVER =====
    for k = 1:4
        if gain_pending(k)

            oldGain = gain(k);
            newGain = chooseSafeGain(oldGain);

            if isempty(newGain)
                newGain = valid_gains(1);
            end

            fprintf(" Ajuste seguro (%s): %d → %d dB\n", dirs(k), oldGain, newGain);

            try
                release(rx{k});
            catch
                pause(0.05);
            end

            gain(k) = newGain;

            try
                rx{k} = comm.SDRRTLReceiver( ...
                    "RadioAddress", address(k), ...
                    "CenterFrequency", fc, ...
                    "SampleRate", fs, ...
                    "TunerGain", gain(k), ...
                    "EnableTunerAGC", false, ...
                    "SamplesPerFrame", Ns, ...
                    "OutputDataType", "double");
            catch
                gain(k) = valid_gains(1);
                rx{k} = comm.SDRRTLReceiver( ...
                    "RadioAddress", address(k), ...
                    "CenterFrequency", fc, ...
                    "SampleRate", fs, ...
                    "TunerGain", gain(k), ...
                    "EnableTunerAGC", false, ...
                    "SamplesPerFrame", Ns, ...
                    "OutputDataType", "double");
            end

            gain_pending(k) = false;
            pause(0.07);
        end
    end

    %% ----- Recalibración -----
    if autoRecal && toc(lastRecalT) > recal_interval
        if max(PdB)-min(PdB) < 3
            nrec=20;
            Ptmp=zeros(1,4);
            for r=1:nrec
                for k=1:4
                    [y,len]=rx{k}();
                    if len>0
                        Ptmp(k)=Ptmp(k)+mean(abs(y).^2);
                    end
                end
                pause(0.01);
            end
            Ptmp=Ptmp/nrec;
            PdB_tmp=10*log10(Ptmp+eps);
            ref_tmp=max(PdB_tmp);
            off_tmp=10.^((ref_tmp-PdB_tmp)/10);

            offset_lin=(1-recal_alpha)*offset_lin + recal_alpha*off_tmp;
            fprintf("\n🔄 Recalibración suave aplicada.\n");
        end
        lastRecalT=tic;
    end

    pause(pauseTime);
    th_prev = th_deg;
end

%% ---------------------- LIMPIEZA -----------------------------
for k = 1:4
    try release(rx{k}); end
end

disp("✔ Finalizado.");


