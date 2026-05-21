% Start collecting information

% If no DataStructure exist yet

DataStruct = struct();

%% New Mouse
% NB: Remember to open up the datastructure before starting(!)

n = size(DataStruct,2)+1;

% DataStruct(n).Mouse = input('Enter Mouse Name:','s');

[file, path] = uigetfile('*.tif', 'Select Hypoxic Image Stk');
[file_ab, path_ab] = uigetfile('*.tif', 'Select Beta-Amyloid Image');

DataStruct(n).hypo_file = file;
DataStruct(n).hypo_path = path;
DataStruct(n).ab_file = file_ab;
DataStruct(n).ab_path = path_ab;

%Mouse

Temp = split(path,filesep);
DataStruct(n).MouseID = string(Temp(end-1));

%% Edit existing mouse

clearvars -except DataStruct

n = 7;

%% Reading the file

img3D_hypoxic = tiffreadVolume(fullfile(DataStruct(n).hypo_path,DataStruct(n).hypo_file));
ab_raw = double(imread(fullfile(DataStruct(n).ab_path,DataStruct(n).ab_file)));

img3D_hypoxic(img3D_hypoxic == 1) = 2^16;
mean_hypoxic = mean(img3D_hypoxic,3);

%% Flatfield Correction

ab_flatfield = imgaussfilt(ab_raw,50);

ab_corr = ab_raw./ab_flatfield;
ab_corr = ab_corr/max(ab_corr(:)); % rescaling

%% Thresholding and masking the Beta-Amyloid image

thr = 0.51; % could be set manually and dynamically

figure('Color','w','Position',[131 121 1061 622])
% figure('Color','w','Position',[435 335 1592 917]),
subplot(2,3,1)
histogram(ab_raw);
title('Raw Distribution')
subplot(2,3,2:3)
hist = histogram(ab_corr);
hold on
plot([thr thr],[0 max(hist.BinCounts)],'r--')
title('Flattened Distribution')
subplot(2,3,4)
imagesc(ab_raw)
title('Raw Image')
subplot(2,3,5)
imagesc(ab_corr)
title('Flatfield Corrected')
subplot(2,3,6)
ab_masked = ab_corr;
ab_masked(ab_masked<=thr) = 0;
imagesc(ab_masked)
title('Masked Beta-Amyloid Image')

% when threshold looks agreeable, continue to next section

DataStruct(n).thr = thr;

%% Plotting the Averaged Hypoxic Pockets + Ab-Deposits

norm_hypoxic = -(mean_hypoxic-min(mean_hypoxic(:)))/(max(mean_hypoxic(:))-min(mean_hypoxic(:)));
norm_ab = (ab_masked-thr)/(max(ab_masked(:))-thr);
norm_ab(norm_ab<0) = 0;

% figure('Color','w','Position',[111 666 2026 611]),
figure('Color','w','Position',[131 202 1245 541])
ax1 = subplot(1,3,1);
hyp = surfc(norm_hypoxic*100);
xlim([0 512]), ylim([0 512]), zlim([-110 10])
hyp(1).EdgeAlpha = 0.01;
zlabel('Hypoxic Pocket Frequency in %')
view(-26,15)
colormap(ax1,"turbo")
title('Hypoxic Pocket Frequency')
ax2 = subplot(1,3,2);
ab = surfc(norm_ab);
xlim([0 512]), ylim([0 512]), zlim([-1 1.1])
ab(1).EdgeAlpha = 0.01;
colormap(ax2,"cool")
view(-26,15)
title('Beta-Amyloid Deposits')
% Colocalizing contours
ax3 = subplot(1,3,3);
hold on
m = 50;  % number of contour levels
green_l   = [zeros(m,1), linspace(0.3,1,m)', zeros(m,1)];   % dark→bright green
magenta_l = [linspace(0.3,1,m)', zeros(m,1), linspace(0.3,1,m)'];  % dark→bright magenta

conhypo = -norm_hypoxic;
levelhypo = linspace(min(conhypo(:)), max(conhypo(:)), m);
levelab = linspace(min(norm_ab(:)), max(norm_ab(:)), m);
% Drawing
for k = 1:m
    contour(conhypo, [levelhypo(k) levelhypo(k)], ...
        'LineWidth', 1.5, ...
        'LineColor', green_l(k,:));
end
for k = 1:m
    contour(norm_ab, [levelab(k) levelab(k)], ...
        'LineWidth', 1.5, ...
        'LineColor', magenta_l(k,:));
end
axis image;
title('Colocalization Contours');

%% Quantification Measures of Plaques and Hypoxic Pockets
% threshold without watershedding

% smoothen peaks
hp_sm = imgaussfilt(conhypo,2);
ab_sm = imgaussfilt(norm_ab,2);

% set threshold masks for peak-analysis
thr_hp = 0.05; hp_mask = hp_sm>thr_hp;
thr_ab = 0.01; ab_mask = ab_sm>thr_ab;

% label coherent peaks (without watershedding)
hp_label = bwlabel(hp_mask);
ab_label = bwlabel(ab_mask);

hp_props = regionprops(hp_label, hp_sm, ...
    'Centroid', ...          % [x,y] location
    'Area', ...              % size in pixels
    'MaxIntensity', ...      % peak brightness
    'MeanIntensity', ...     % average brightness
    'EquivDiameter', ...     % diameter of equivalent circle
    'Perimeter', ...         % outline length
    'Eccentricity');         % 0=circle, 1=line

DataStruct(n).hp_props = hp_props;

ab_props = regionprops(ab_label, ab_sm, ...
    'Centroid', ...          % [x,y] location
    'Area', ...              % size in pixels
    'MaxIntensity', ...      % peak brightness
    'MeanIntensity', ...     % average brightness
    'EquivDiameter', ...     % diameter of equivalent circle
    'Perimeter', ...         % outline length
    'Eccentricity');         % 0=circle, 1=line

DataStruct(n).ab_props = ab_props;

% peak locations for hypo
hypo_peak_locs = find(imregionalmax(hp_sm.*hp_mask));
[hp_x,hp_y] = ind2sub(size(conhypo),hypo_peak_locs);

DataStruct(n).hp_peaklocs = hypo_peak_locs;

% peak locations for beta-amyloid deposits
ab_peak_locs = find(imregionalmax(ab_sm.*ab_mask));
[ab_x,ab_y] = ind2sub(size(norm_ab),ab_peak_locs);

DataStruct(n).ab_peaklocs = ab_peak_locs;

% figure('Color','w','Position',[309 526 1469 592]),
figure('Color','w','Position',[131 202 1245 541])
subplot(1,2,1)
imagesc(conhypo)
hold on
scatter(hp_y,hp_x,'k*')
title('Hypoxic Pocket Frequency Peaks')
subplot(1,2,2)
imagesc(norm_ab)
hold on
scatter(ab_y,ab_x,'k*')
title('Beta-Amyloid Deposit Peaks')

%% Quantification Measures of Plaques and Hypoxic Pockets
% threshold with watershedding

% finds valleys (by finding inverted peaks)
hp_inv  = max(hp_sm(:)) - hp_sm;
hp_ws   = watershed(hp_inv);

ab_inv  = max(ab_sm(:)) - ab_sm;
ab_ws   = watershed(ab_inv);

% apply the masks found by previous thresholding
hp_ws_peaks = hp_ws .* hp_mask;
ab_ws_peaks = ab_ws .* ab_mask;

% consider performing "regionprops" again for watershedded structure

%% Cross-correlating Affected Areas

hypfilt = imgaussfilt(conhypo,50);
abfilt = imgaussfilt(norm_ab,50);

% figure('Color','w','Position',[196 154 2015 1106]),
figure('Color','w','Position',[254 95 1311 671])
subplot(2,4,1)
imagesc(conhypo)
title('Hypoxic Pocket Frequency by Pixel')
subplot(2,4,5)
imagesc(norm_ab)
title('Amyloid Deposits by Pixel')
subplot(2,4,2)
imagesc(hypfilt)
title('Hypoxic Pocket Areas')
subplot(2,4,6)
imagesc(abfilt)
title('Amyloid Deposit Areas')
subplot(2,4,3:4)
scatter(hypfilt(:),abfilt(:),'k.');
hold on
[p,S] = polyfit(hypfilt(:),abfilt(:),1);
p_values = getpval(p,S);
xfit = linspace(min(hypfilt(:)), max(hypfilt(:)), 100);
yfit = polyval(p,xfit);
plot(xfit, yfit, 'r-','LineWidth',2)
xlabel('Hypoxic Pocket Area Frequency')
ylabel('Beta-Amyloid Area Frequency')
subplot(2,4,7)
conhypo_norm = (conhypo - mean(conhypo(:))) / std(conhypo(:));
norm_ab_norm = (norm_ab - mean(norm_ab(:))) / std(norm_ab(:));
% Cross-correlation via FFT (fast)
corr_map = real(ifft2(fft2(conhypo_norm) .* conj(fft2(norm_ab_norm))));
corr_map = fftshift(corr_map);                % center the zero-lag peak
corr_map = corr_map / numel(conhypo);            % normalize to get Pearson-like scale
imagesc(corr_map);
colormap hot;
axis image;
title('Fine 2D CC Map');

subplot(2,4,8)
abfilt_norm = (abfilt - mean(abfilt(:))) / std(abfilt(:));
hypfilt_norm = (hypfilt - mean(hypfilt(:))) / std(hypfilt(:));
% Cross-correlation via FFT (fast)
corr_map = real(ifft2(fft2(abfilt_norm) .* conj(fft2(hypfilt_norm))));
corr_map = fftshift(corr_map);                % center the zero-lag peak
corr_map = corr_map / numel(abfilt);            % normalize to get Pearson-like scale
imagesc(corr_map);
axis image;
title('Coarse 2D CC Map');
colormap("hot")

DataStruct(n).p = p;
DataStruct(n).S = S;

save(fullfile(cd,'DataStruct.mat'),'DataStruct')

%% KL-divergences, 2D-Xcorr and Monte Carlo 

kl = kl_divergence_2d(hypfilt, abfilt);
x2d = xcorr2(hypfilt,abfilt);

kl_scr = nan(1,1000);
x2d_scr = nan(1,1000);
for s = 1:1000
    P_scrambled = scramble_shuffle(abfilt);
    P_scr_sm = imgaussfilt(P_scrambled,50);
    kl_scr(s) = kl_divergence_2d(hypfilt, P_scr_sm);
    x2d_scr(s) = xcorr2(hypfilt,P_scr_sm);
end

% Make CFDs of both kl_scr and x2d_scr
% 

[f, x] = ecdf(kl_scr);
figure('Color','w'),
plot(x, f);

[f2, x2] = ecdf(x2d_scr);
figure('Color','w'),
plot(x2, f2);




%% Nested Functions

function kl = kl_divergence_2d(P, Q)
    % P and Q are 2D probability matrices (must sum to 1)
    
    % Normalize to ensure valid distributions
    P = P / sum(P(:));
    Q = Q / sum(Q(:));
    
    % Avoid log(0) by only computing where P > 0
    mask = P > 0;
    
    % Add small epsilon to Q to avoid division by zero
    epsilon = 1e-10;
    Q = Q + epsilon;
    Q = Q / sum(Q(:));  % renormalize after adding epsilon
    
    kl = sum(P(mask) .* log(P(mask) ./ Q(mask)));
end

function P_scrambled = scramble_shuffle(P)
    idx = randperm(numel(P));
    P_scrambled = reshape(P(idx), size(P));
end

function p_values = getpval(p,S)

% Get covariance matrix of coefficients
C = (inv(S.R) * inv(S.R)') * S.normr^2 / S.df;

% Standard errors of coefficients
se = sqrt(diag(C));

% t-statistics for each coefficient
t_stats = p' ./ se;

% Two-tailed p-values
p_values = 2 * (1 - tcdf(abs(t_stats), S.df));

end
