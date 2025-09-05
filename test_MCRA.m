% MCRA测试用转成python版本
LENGTH = length(m1);
BLOCK = 256;
OVERLAP = BLOCK/2;
SHIFT = BLOCK/2;
HALF = BLOCK/2;
fs = 48000;

win = sin(pi * [1 - 0.5:BLOCK - 0.5]'/(BLOCK + 1));
ITR = fix(LENGTH/OVERLAP);
last_x1 = zeros(OVERLAP, 1);
NUM_FRAMES = 60;
mean30 = zeros(HALF + 1, 1);
lambda_d = zeros(HALF + 1, 1);
xk_prev = zeros(HALF + 1, 1);
last_gain = ones(HALF + 1, 1);
gain = ones(HALF + 1, 1);
ksi = ones(HALF + 1, 1);
gammak = zeros(HALF + 1, 1);
musical_noise_control = 0.01;

b = [0.25, 0.5, 0.25];
sf_buff = zeros(3, 1);
S_f = zeros(HALF + 1, 1);
S = ones(HALF + 1, 1);
last_S = ones(HALF + 1, 1);
S_min = ones(HALF + 1, 1);
Pr = zeros(HALF + 1, 1);
Sr = zeros(HALF + 1, 1);
I = zeros(HALF + 1, 1);
last_I = ones(HALF + 1, 1);
p = ones(HALF + 1, 1);
rho = 0.9998;
rho2 = 0.8;

w = zeros(HALF + 1, 1);
w(1:128) = 1/128 * (128 - abs((1:128) - 64));
w(129:end) = 0.1;
speech_prob_win = w/sum(w);
last_I(:) = speech_prob_win;

last_output = zeros(OVERLAP, 1);
output = zeros(LENGTH, 1);
test_gain = ones(HALF + 1, 1);
test_gain(1:128) = 0.25;
test_gain(129:end) = 0.75;

for n = 1:ITR
    x1 = m1((n - 1) * SHIFT + 1:n * SHIFT);
    xx1 = [last_x1;x1] .* win;
    X1 = fft(xx1);
    last_x1(:) = x1;
    
    abs_X1 = abs(X1(1:HALF + 1));
    pow_X1 = abs_X1 .^ 2;
    
    
    sf_buff(:) = zeros(3, 1);
    for k = 1:HALF + 1
        sf_buff(:) = [sf_buff(2:end);pow_X1(k)];
        S_f(k) = b * sf_buff;
    end
    if n == 1
        last_S(:) = S_f;
        S(:) = S_f;
    else
        S(:) = 0.85 * last_S + 0.15 * S_f;
    end

    if n <= NUM_FRAMES
        if n == 1
            mean30(:) = pow_X1;
        else
            mean30(:) = mean30 + pow_X1;
        end
        
        if n == NUM_FRAMES
            mean30(:) = mean30/NUM_FRAMES;
            lambda_d(:) = mean30;
            xk_prev(:) = pow_X1;
            S_min(:) = mean30;
        end
    else
        temp = lambda_d;
        gammak(:) = min(pow_X1 ./ temp, 40.0);
        ksi(:) = 0.98 * xk_prev ./ temp + 0.02 * max(gammak - 1, 0.0);
        ksi(:) = max(musical_noise_control, ksi);
        gain(:) = ksi./(1.0 + ksi);
        gain(:) = max(musical_noise_control, gain);
        % last_gain(:) = 0.6 * last_gain(:) + 0.4 * gain;
        % last_gain(:) = gain;

        for k = 1:HALF + 1
            if S_min(k) < S(k)
                S_min(k) = rho * S_min(k) + (1 - rho)/(1 - rho2) * (S(k) - rho2 * last_S(k));
                if S_min(k) < 1e-15
                    S_min(k) = 1e-15;
                end
            else
                S_min(k) = S(k);
            end
        end
        
        Pr(:) = pow_X1 ./ S_min;
        Sr(:) = S ./ S_min;
        for k = 1:HALF + 1
            I(k) = 0;
            if Pr(k) >= 2.0 && Sr(k) >= 1.67
                I(k) = 1;
            end
        end
        
        % p(:) = 0.98 .* p + 0.02 .* I;
        p(:) = 0.98 + 0.02 .* I;
        lambda_d(:) = p .* lambda_d + (1 - p) .* pow_X1;
        
%         for k = 1:HALF + 1
%             p(k) = 0.98 + 0.02 .* I(k);
%             if p(k) > 0.98
%                 last_gain(k) = 0.6 * last_gain(k) + 0.4 * gain(k);
%             else
%                 last_gain(k) = 0.9 * last_gain(k);
%             end
%         end

        last_gain(:) = 0.6 * last_gain + 0.4 * gain;
        xk_prev(:) = pow_X1 .* (last_gain.^2);
    end
    last_S(:) = S;

    % test bug
    % GAIN = [test_gain;test_gain(end - 1:-1:2)];
    GAIN = [last_gain;last_gain(end - 1:-1:2)];
    % filt = real(ifft(X1 .* GAIN)) .* win * td_gain(n);
    filt = real(ifft(X1 .* GAIN)) .* win;
    output((n - 1) * SHIFT + 1:n * SHIFT) = filt(1:OVERLAP) + last_output;
    last_output(:) = filt(OVERLAP + 1:end);
end
figure(2);spectrogram(output, 512, 128, 512, 'yaxis');
figure(3);spectrogram(m1, 512, 128, 512, 'yaxis');
t = 0:length(m1) - 1;
figure(1);subplot(2, 1, 1);plot(t, m1);
hold on;
plot(t, output);


clearvars -except fs m1 m2 m3 m4 output output2 out omni dir bone
% clearvars -except m1 m2 m3 m4 m5 output output2 fs forward backward freq noisy td_gain db_level
