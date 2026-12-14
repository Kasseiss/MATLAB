function metrics = digital_filter_lab(outDir, Fs, drawFigures)
% Three digital low-pass designs; Signal Processing Toolbox required.
% Run digital_filter_lab to create PNG, CSV and MAT output next to this file.
if nargin < 1 || isempty(outDir), outDir = fullfile(fileparts(mfilename('fullpath')), 'results'); end
if nargin < 2 || isempty(Fs), Fs = 20; end            % Simulation assumption (Hz)
if nargin < 3, drawFigures = true; end
if ~isfolder(outDir), mkdir(outDir); end
Op = 20; Os = 30; Rp = 2; Rs = 12;                 % rad/s, rad/s, dB, dB
assert(isscalar(Fs) && isfinite(Fs) && pi*Fs > Os, 'Fs must exceed 30/pi Hz.');
Wp = Op/(pi*Fs); Ws = Os/(pi*Fs);
[nB,Wb] = buttord(Wp,Ws,Rp,Rs);
[bB,aB] = butter(nB,Wb);
[nC,Wc] = cheb1ord(Wp,Ws,Rp,Rs);
[bC,aC] = cheby1(nC,Rp,Wc);
omega = unique([linspace(0,pi,65537)'; Op/Fs; Os/Fs]);
ip = omega<=Op/Fs; is = omega>=Os/Fs;
db = @(x) 20*log10(max(abs(x),1e-14));
found = false;
for nF=2:2:512
    bF = fir1(nF,(Op+Os)/(2*pi*Fs),'low',hamming(nF+1),'scale');
    gF = db(freqz(bF,1,omega));
    if min(gF(ip))>=-Rp && max(gF(is))<=-Rs
        found=true; break;
    end
end
assert(found,'No Hamming FIR found within the tested even orders.');
b = {bF,bB,bC}; a = {1,aB,aC};
names = {'Hamming FIR','Butterworth IIR','Chebyshev I IIR'};
orders = [nF;nB;nC]; d = zeros(numel(omega),3); h = complex(d);
metrics = zeros(3,7);
t = (0:1/Fs:16-1/Fs)';
x = sin(12*t)+0.7*sin(44*t);
y = zeros(numel(t),3);
for k=1:3
    h(:,k) = freqz(b{k},a{k},omega);
    d(:,k) = db(h(:,k));
    edges = db(freqz(b{k},a{k},[Op;Os]/Fs));
    tones = db(freqz(b{k},a{k},[12;44]/Fs));
    poles = roots(a{k}); radius = max([0;abs(poles(:))]);
    metrics(k,:) = [orders(k), -edges(1), -edges(2), -min(d(ip,k)), -max(d(is,k)), radius, tones(2)-tones(1)];
    assert(metrics(k,4)<=Rp+1e-7 && metrics(k,5)>=Rs-1e-7 && radius<1, 'Filter failed specification or stability.');
    y(:,k) = filter(b{k},a{k},x);
end
assert(max(abs(bF-fliplr(bF)))<1e-13,'FIR is not symmetric.');
disp(version);
fid = fopen(fullfile(outDir,'metrics.csv'),'w');
assert(fid>=0,'Unable to open metrics.csv for writing.');
fprintf(fid,'Filter,Order,LossAt20_dB,AttenuationAt30_dB,MaxPassLoss_dB,MinStopAtten_dB,MaxPoleRadius,RelativeToneGain44vs12_dB\n');
for k=1:3
    fprintf(fid,'%s,%d,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f\n', names{k},metrics(k,:));
    fprintf('%s, order %d: max passband loss %.6f dB; min stopband attenuation %.6f dB\n',names{k},orders(k),metrics(k,4),metrics(k,5));
end
fclose(fid);
save(fullfile(outDir,'filter_data.mat'),'t','x','y','b','a','Fs','Op','Os','Rp','Rs','omega','h','metrics','names');
if ~drawFigures, return; end
c = [0.10 0.37 0.65; 0.82 0.32 0.12; 0.07 0.55 0.40];
f = figure('Visible','off','Color','w','Position',[50 50 1200 850]);
tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
ax=nexttile([1 2]); hold on;
for k=1:3, plot(omega*Fs,d(:,k),'Color',c(k,:),'LineWidth',1.8); end
plot([0 Op],[-Rp -Rp],'k--','HandleVisibility','off');
plot([Os pi*Fs],[-Rs -Rs],'k--','HandleVisibility','off');
xline(Op,':','HandleVisibility','off'); xline(Os,':','HandleVisibility','off');
grid on; box on; xlim([0 pi*Fs]); ylim([-70 3]); xlabel('Angular frequency (rad/s)'); ylabel('Magnitude (dB)');
title('A. Digital low-pass response and design limits'); legend(names,'Location','southwest');
ax=nexttile; hold on;
for k=1:3, plot(omega(ip)*Fs,unwrap(angle(h(ip,k))),'Color',c(k,:),'LineWidth',1.6); end
grid on; box on; xlabel('Angular frequency (rad/s)'); ylabel('Phase (rad)'); title('B. Passband phase');
ax=nexttile; hold on;
plot(t,x,'Color',[.68 .68 .68],'DisplayName','Input','LineWidth',1);
for k=1:3, plot(t,y(:,k),'Color',c(k,:),'DisplayName',names{k},'LineWidth',1.2); end
grid on; box on; xlim([10 11.6]); xlabel('Time (s)'); ylabel('Amplitude'); title('C. Response to 12 + 44 rad/s'); legend('Location','southoutside','NumColumns',2);
sgtitle('FIR vs. Butterworth vs. Chebyshev I  |  MATLAB');
exportgraphics(f,fullfile(outDir,'digital_filter_matlab.png'),'Resolution',180);
exportgraphics(f,fullfile(outDir,'digital_filter_matlab.pdf'),'ContentType','vector');
savefig(f,fullfile(outDir,'digital_filter_matlab.fig')); close(f);
end
