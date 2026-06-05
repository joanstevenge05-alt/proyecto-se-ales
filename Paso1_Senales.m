%% ==========================================================
% PROYECTO FINAL
% PROCESAMIENTO DE SEÑALES
% Ecualizador Espectral con STFT
%% ==========================================================

clear;
close all;
clc;

%% ==========================================================
%% PASO 1 - CONFIGURACION Y SEÑALES DE PRUEBA
%% ==========================================================

fs = 44100;

t = (0:fs-1)/fs;

%% Señal Chirp

x_chirp = chirp(t,200,1,4000);

%% Señal de tonos

x_tonos = 0.5*sin(2*pi*440*t) + ...
          0.3*sin(2*pi*1000*t) + ...
          0.2*sin(2*pi*3000*t);

%% Audio real

[x_audio,fs_audio] = audioread('audio.ogg');

if size(x_audio,2) > 1
    x_audio = x_audio(:,1);
end

x_audio = resample(x_audio,fs,fs_audio);

%% Figura 1

figure;

subplot(3,1,1)
plot(t,x_chirp)
title('Señal Chirp')
xlabel('Tiempo (s)')
ylabel('Amplitud')

subplot(3,1,2)
plot(t,x_tonos)
title('Suma de Tonos')
xlabel('Tiempo (s)')
ylabel('Amplitud')

subplot(3,1,3)
plot((0:length(x_audio)-1)/fs,x_audio)
title('Audio Real')
xlabel('Tiempo (s)')
ylabel('Amplitud')

%% ==========================================================
%% RUIDO AWGN
%% ==========================================================

SNR_dB = 10;

potencia = mean(x_chirp.^2);

potencia_ruido = potencia/(10^(SNR_dB/10));

ruido = sqrt(potencia_ruido)*randn(size(x_chirp));

x_ruidosa = x_chirp + ruido;

%% Figura 2

figure;

subplot(2,1,1)
plot(t,x_chirp)
title('Chirp Original')
xlabel('Tiempo (s)')
ylabel('Amplitud')

subplot(2,1,2)
plot(t,x_ruidosa)
title('Chirp con Ruido AWGN (10 dB)')
xlabel('Tiempo (s)')
ylabel('Amplitud')

%% ==========================================================
%% PASO 2 - FILTRO FIR Y VENTANA HANN
%% ==========================================================

N_fft = 512;

M = N_fft - 1;

fc_norm = 1/N_fft;

h0_hann = fir1(M,...
               fc_norm,...
               'low',...
               hann(M+1));

%% Figura 3

figure;
freqz(h0_hann,1,1024,fs);
title('Filtro FIR Prototipo');

%% Ventana Hann

w_hann = hann(N_fft);

%% Figura 4

figure;
freqz(w_hann,1,1024,fs);
title('Ventana Hann');

%% ==========================================================
%% PASO 3 - STFT DEL CHIRP
%% ==========================================================

hop = N_fft/2;

[S,f,t_stft] = stft(x_chirp,fs,...
    'Window',w_hann,...
    'OverlapLength',N_fft-hop,...
    'FFTLength',N_fft,...
    'FrequencyRange','onesided');

%% Figura 5

figure;

imagesc(t_stft,...
        f/1000,...
        20*log10(abs(S)+1e-10))

axis xy
colorbar

xlabel('Tiempo (s)')
ylabel('Frecuencia (kHz)')

title('Espectrograma STFT - Chirp')

clim([-80 0])

%% ==========================================================
%% COMPARACION DE VENTANAS
%% ==========================================================

N_corta = 128;

[S1,f1,t1] = stft(x_chirp,fs,...
    'Window',hann(N_corta),...
    'OverlapLength',N_corta/2,...
    'FFTLength',N_corta,...
    'FrequencyRange','onesided');

N_larga = 2048;

[S2,f2,t2] = stft(x_chirp,fs,...
    'Window',hann(N_larga),...
    'OverlapLength',N_larga/2,...
    'FFTLength',N_larga,...
    'FrequencyRange','onesided');

[S3,f3,t3] = stft(x_chirp,fs,...
    'Window',rectwin(512),...
    'OverlapLength',256,...
    'FFTLength',512,...
    'FrequencyRange','onesided');

%% Figura 6

figure;

subplot(3,1,1)

imagesc(t1,f1/1000,20*log10(abs(S1)+1e-10))

axis xy

title('Hann N = 128')

ylabel('kHz')

colorbar

subplot(3,1,2)

imagesc(t2,f2/1000,20*log10(abs(S2)+1e-10))

axis xy

title('Hann N = 2048')

ylabel('kHz')

colorbar

subplot(3,1,3)

imagesc(t3,f3/1000,20*log10(abs(S3)+1e-10))

axis xy

title('Rectangular N = 512')

xlabel('Tiempo (s)')

ylabel('kHz')

colorbar

%% ==========================================================
%% PASO 4 - FILTRO PROTOTIPO KAISER
%% ==========================================================

N_bancos = 16;

M_proto = 256;

fc_norm = 1/N_bancos;

beta_kaiser = 5;

h0 = fir1(M_proto,...
          fc_norm,...
          'low',...
          kaiser(M_proto+1,beta_kaiser));

%% Figura 7

figure;

freqz(h0,1,4096,fs);

title('Filtro Prototipo Kaiser');

%% ==========================================================
%% BANCO DFT MODULADO
%% ==========================================================

n_idx = (0:M_proto)';

H_banco = complex(zeros(M_proto+1,N_bancos));

for k = 0:N_bancos-1

    H_banco(:,k+1) = h0(:).* ...
                     exp(1j*2*pi*k*n_idx/N_bancos);

end

disp('Tamano banco:')
disp(size(H_banco))

%% Figura 8

figure;
hold on;

for k = 1:N_bancos

    [H,w] = freqz(H_banco(:,k),...
                  1,...
                  4096,...
                  fs);

    plot(w/1000,...
         20*log10(abs(H)+1e-12),...
         'LineWidth',1)

end

xlabel('Frecuencia (kHz)')
ylabel('Magnitud (dB)')

title('Banco DFT Modulado - 16 Canales')

ylim([-100 10])

grid on
N_fft = 512;

ventanas_test = {hann(N_fft), ...
    hamming(N_fft), ...
    rectwin(N_fft), ...
    bartlett(N_fft), ...
    blackman(N_fft)};

nombres = {'Hann',...
    'Hamming',...
    'Rectangular',...
    'Bartlett',...
    'Blackman'};

hops_test = [256 128 64];

fprintf('\n');
fprintf('%-15s %-10s %-10s\n','Ventana','Hop','COLA');
fprintf('---------------------------------------\n');

for i = 1:length(ventanas_test)

    for j = 1:length(hops_test)

        ok = iscola(ventanas_test{i},hops_test(j));

        fprintf('%-15s %-10d %-10d\n',...
            nombres{i},...
            hops_test(j),...
            ok);

    end

end
iscola(hann(512,'periodic'),256)

iscola(hamming(512,'periodic'),256)

iscola(bartlett(512),256)
%% ==========================================================
%% PRUEBA DE RECONSTRUCCION
%% ==========================================================

N_fft = 512;

ventana = hann(N_fft,'periodic');

hop = N_fft/2;

[S,f,t_stft] = stft(x_audio,fs,...
    'Window',ventana,...
    'OverlapLength',N_fft-hop,...
    'FFTLength',N_fft,...
    'FrequencyRange','onesided');

x_rec = istft(S,fs,...
    'Window',ventana,...
    'OverlapLength',N_fft-hop,...
    'FFTLength',N_fft,...
    'FrequencyRange','onesided');

%% Ajustar longitudes

L = min(length(x_audio),length(x_rec));

x_audio2 = x_audio(1:L);

x_rec = x_rec(1:L);

%% Error RMS

error_rms = rms(x_audio2 - x_rec);

fprintf('\n');
fprintf('Error RMS = %.12f\n',error_rms);
%% ==========================================================
%% PASO 7 - ECUALIZADOR ESPECTRAL
%% ==========================================================

N_fft = 512;

hop = N_fft/2;

ventana = hann(N_fft,'periodic');

[S,f,t_s] = stft(x_audio,fs,...
    'Window',ventana,...
    'OverlapLength',N_fft-hop,...
    'FFTLength',N_fft,...
    'FrequencyRange','onesided');

%% Definición del ecualizador

bandas_eq = [
    0    300   -6;
    300   1000    0;
    1000   4000    3;
    4000  fs/2   -12
    ];

G_eq = ones(size(f));

for i = 1:size(bandas_eq,1)

    idx = (f >= bandas_eq(i,1)) & ...
        (f < bandas_eq(i,2));

    G_eq(idx) = 10^(bandas_eq(i,3)/20);

end

%% Aplicar ganancias

S_eq = S .* G_eq;

%% Figura

figure;

subplot(2,1,1)

imagesc(t_s,...
    f/1000,...
    20*log10(abs(S)+1e-10))

axis xy

title('STFT Original')

ylabel('Frecuencia (kHz)')

colorbar

subplot(2,1,2)

imagesc(t_s,...
    f/1000,...
    20*log10(abs(S_eq)+1e-10))

axis xy

title('STFT Ecualizada')

xlabel('Tiempo (s)')
ylabel('Frecuencia (kHz)')

colorbar
%% ==========================================================
%% PASO 8 - RECONSTRUCCION DEL AUDIO ECUALIZADO
%% ==========================================================

x_eq = istft(S_eq,fs,...
    'Window',ventana,...
    'OverlapLength',N_fft-hop,...
    'FFTLength',N_fft,...
    'FrequencyRange','onesided');

%% Ajustar longitud

L = min(length(x_audio),length(x_eq));

x_eq = x_eq(1:L);

%% Guardar archivo

audiowrite('audio_ecualizado.wav',x_eq,fs);

%% Comparación temporal

figure;

subplot(2,1,1)
plot((0:L-1)/fs,x_audio(1:L))
title('Audio Original')
xlabel('Tiempo (s)')
ylabel('Amplitud')

subplot(2,1,2)
plot((0:L-1)/fs,x_eq)
title('Audio Ecualizado')
xlabel('Tiempo (s)')
ylabel('Amplitud')
%% ==========================================================
%% PASO 9 - METRICAS DE DESEMPEÑO
%% ==========================================================

L = min(length(x_audio),length(x_eq));

x_ref = x_audio(1:L);
x_proc = x_eq(1:L);

%% Energías

E_original = sum(x_ref.^2);

E_ecualizada = sum(x_proc.^2);

%% Error RMS

error_rms = rms(x_ref - x_proc);

%% Relación señal-error

SER = 10*log10( ...
    sum(x_ref.^2) / ...
    sum((x_ref-x_proc).^2) );

%% Mostrar resultados

fprintf('\n');
fprintf('ENERGIA ORIGINAL     = %.6f\n',E_original);
fprintf('ENERGIA ECUALIZADA   = %.6f\n',E_ecualizada);
fprintf('ERROR RMS            = %.12f\n',error_rms);
fprintf('SER (dB)             = %.4f\n',SER);
%% ==========================================================
%% PASO 10 - SUPRESION DE RUIDO ESPECTRAL
%% ==========================================================

N_fft = 512;
hop = N_fft/2;
ventana = hann(N_fft,'periodic');

%% STFT de la señal ruidosa

[S_ruido,f,t_r] = stft(x_ruidosa,fs,...
'Window',ventana,...
'OverlapLength',N_fft-hop,...
'FFTLength',N_fft,...
'FrequencyRange','onesided');

%% Umbral espectral (menos agresivo)

umbral = 0.02*max(abs(S_ruido(:)));

S_filtrada = S_ruido;

S_filtrada(abs(S_ruido) < umbral) = 0;

%% Reconstrucción temporal

x_denoise = istft(S_filtrada,fs,...
    'Window',ventana,...
    'OverlapLength',N_fft-hop,...
    'FFTLength',N_fft,...
    'FrequencyRange','onesided');

%% Ajustar longitud

L = min(length(x_chirp),length(x_denoise));

x_ref = x_chirp(1:L);
x_r   = x_ruidosa(1:L);
x_d   = x_denoise(1:L);

%% Corregir escala

ganancia = rms(x_ref) / rms(x_d);

x_d = ganancia * x_d;

%% Actualizar señal filtrada

x_denoise = x_d;
%% Ajustar longitud

L = min(length(x_chirp),length(x_denoise));

x_ref = x_chirp(1:L);
x_r   = x_ruidosa(1:L);
x_d   = x_denoise(1:L);

%% IMPORTANTE:
%% NO NORMALIZAR x_denoise
%% NO HACER max(abs(x_denoise))
%% porque altera el cálculo del SNR

%% Guardar archivo

audiowrite('chirp_denoise.wav',x_d,fs);

%% Figura comparativa

figure;

subplot(2,1,1)

imagesc(t_r,...
f/1000,...
20*log10(abs(S_ruido)+1e-10))

axis xy
colorbar

title('Chirp con Ruido')

ylabel('Frecuencia (kHz)')

subplot(2,1,2)

imagesc(t_r,...
f/1000,...
20*log10(abs(S_filtrada)+1e-10))

axis xy
colorbar

title('Chirp despues de la Supresion de Ruido')

xlabel('Tiempo (s)')
ylabel('Frecuencia (kHz)')

%% ==========================================================
%% PASO 10B - METRICAS DE SUPRESION DE RUIDO
%% ==========================================================

x_ref = x_ref(:);
x_r   = x_r(:);
x_d   = x_d(:);

%% Ruido inicial

ruido_inicial = x_r - x_ref;

pot_signal = mean(x_ref.^2);

pot_ruido_inicial = mean(ruido_inicial.^2);

SNR_inicial = 10*log10( ...
pot_signal / pot_ruido_inicial );

%% Ruido final

ruido_final = x_d - x_ref;

pot_ruido_final = mean(ruido_final.^2);

SNR_final = 10*log10( ...
pot_signal / pot_ruido_final );

%% Mejora

mejora = SNR_final - SNR_inicial;

fprintf('\n');
fprintf('---------------------------------\n');
fprintf('METRICAS DE SUPRESION DE RUIDO\n');
fprintf('---------------------------------\n');
fprintf('SNR inicial = %.4f dB\n',SNR_inicial);
fprintf('SNR final   = %.4f dB\n',SNR_final);
fprintf('Mejora      = %.4f dB\n',mejora);
fprintf('---------------------------------\n');

%% Verificacion de amplitudes

fprintf('\n');
fprintf('Max chirp original = %.6f\n',max(abs(x_ref)));
fprintf('Max chirp ruidoso  = %.6f\n',max(abs(x_r)));
fprintf('Max chirp filtrado = %.6f\n',max(abs(x_d)));
