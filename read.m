%  clear all; clc ;
% filename = 'ReceivedTofile-TCPSERVER-2025_10_22_9-46-12.DAT'; % 修改为你的文件路径
% colors = ['r','g','b','k'];
% fid = fopen(filename, 'rb');
% if fid == -1
%     error('无法打开文件');
% end
% 让用户选择文件
[filename, filepath] = uigetfile('*.txt', '选择数据文件');
if isequal(filename, 0)
    disp('用户取消了文件选择');
    return;
end

% 构建完整文件路径
fullfilename = fullfile(filepath, filename);
colors = ['r','g','b','k'];

% 打开文件
fid = fopen(fullfilename, 'rb');
if fid == -1
    error('无法打开文件: %s', fullfilename);
end
frame_count = 0;
data_all = {}; % 用于存储每一帧的数据
while ~feof(fid)
    % 读取9字节beginpack
    beginpack = fread(fid, 9, 'char');
    if numel(beginpack) < 9 || ~strcmp(char(beginpack.'), 'beginpack')
        disp('未检测到 beginpack，跳出循环');
        break;
    end
    % 读取20字节，10个int16，获取帧头信息
    header = fread(fid, 10, 'int16');
    if numel(header) < 10
        disp('帧头信息不足，跳出循环');
        break;
    end
    Ns = header(3); % 采样点数
    Np = header(4); % 脉冲数
    Nc = header(5); % 通道数
    num_samples = Ns * Np * Nc;
    % 读取数据区
    data = fread(fid, num_samples, 'int16');
    if numel(data) < num_samples
        disp('数据长度不足，跳出循环');
        break;
    end
    % 重塑为 [Nc, Ns, Np] 格式
    data = reshape(data, [Nc, Ns, Np]);
    % 读取7字节endpack
    endpack = fread(fid, 7, 'char');
    if numel(endpack) < 7 || ~strcmp(char(endpack.'), 'endpack')
        disp('未检测到 endpack，跳出循环');
        break;
    end
    % 记录帧数据
    frame_count = frame_count + 1;
    data_all{frame_count} = data;
end
fclose(fid);

fprintf('共读取 %d 帧数据\n', frame_count);
%雷达参数
lambda = 3e8/24e9;%波长
dr = 3e8/2/35e6;%距离分辨率
dv = lambda/2/Np/300e-6;%速度分辨率
delpoint = 0;%时域要去掉的前多少个点，前面有直流泄露
newNs = Ns - delpoint;
filename = 'sfc.gif';  % 保存的GIF文件名
range_win = repmat(hann(256)', 1024, 1);  % 或 hann(Ns)'
doppler_win = repmat(hann(1024), 1, 256/2);
figure;
for f = 1:frame_count
    adcdata = data_all{f};
    
    %绘制4个通道的波形
    for ch = 1:4
        % 取第 ch 个通道的数据，转换为 [Np x Ns]
        adc_ch = double(squeeze(adcdata(ch, :, :))).';
        adc_ch = adc_ch(:,delpoint+1:end);%时域数据去掉前面的点

        %1DFFT加窗
        adc_win1 = adc_ch .* range_win;
        IF1 = fft(adc_win1, [], 2);
        IF1 = IF1(:,1:256/2); % 只取正频
        IF1(:,3) = 0;
        %2DFFT加窗
        IF1_win = IF1 .* doppler_win;
        IF2 = fftshift(fft(IF1_win, [], 1),1);
        IF2(Np/2-1:Np/2+3,:) = 0;
        subplot(2, 4, ch);  % 2行4列子图，按通道显示
       for i = 100 : 100%绘制时域数据
        plot(adc_ch(i,:))
             hold on        
       end
             hold off;
        xlabel('采样点(m)');
        ylabel('幅度(m/s)');
        ylim([-32767 32767])
        title(['sfc 通道 ', num2str(ch), ' - 第 ', num2str(f), ' 帧']);
        % 绘制距离-速度图
%         subplot(3, 2, 2+ch);  % 2行2列子图，按通道显示
 %        plot((0:newNs/2-1)*dr,abs(mean(IF_FFT1,1)));
%     //    imagesc((0:newNs/2-1)*dr, (-Np/2+1:Np/2)*dv, 20*log10(abs(IF1)));
        
        subplot(2, 4, 4+ch);  % 2行2列子图，按通道显示
        imagesc((0:newNs/2-1)*dr, (-Np/2+1:Np/2)*dv, 20*log10(abs(IF2)));
        xlim([-5 5]);
        xlabel('距离(m)');
        ylabel('速度(m/s)');
        
        title(['sfc4通道 ', num2str(ch), ' - 第 ', num2str(f), ' 帧']);
        axis tight;
        colorbar;
        
    end
     pause(0.5);%暂停0.5s
    % 获取当前图像帧
    % frame = getframe(gcf);
    % im = frame2im(frame);
    % [imind, cm] = rgb2ind(im, 256);
    % % 写入GIF
    % if f == 1
    %     imwrite(imind, cm, filename, 'gif', 'Loopcount', inf, 'DelayTime', 0.8);
    % else
    %     imwrite(imind, cm, filename, 'gif', 'WriteMode', 'append', 'DelayTime', 0.8);
    % end
end

disp(['GIF保存完成：', filename]);

% clear; clc;
% files = {'adc_data_4.bin'};
% Nc = 4; % 通道数
% Ns = 256; % 采样点数
% Np = 1024; % 脉冲数
% Frame = 1;
% colors = ['r','g','b','k'];
% lambda = 3e8/24e9;
% dr = 3e8/2/50e6;
% dv = lambda/2/Np/300e-6;
% for fidx = 1:length(files)
% filename = files{fidx};
% fid = fopen(filename, 'rb');
% raw = fread(fid, 'int16'); % 数据格式为 int16
% fclose(fid);
% % 校验长度
% expected_len = Nc * Ns * Np * Frame;
% if length(raw) ~= expected_len
%     error(['文件长度不匹配: ', filename]);
% end
% % 重构为 [通道 × 采样点 × 脉冲] 3D矩阵
% raw = reshape(raw, [Frame, Nc, Ns, Np]);
% % ========== 可视化 ========== %
% for f = 1:Frame
% adcdata = squeeze(raw(f, 4, :, :)).';%第三通道,f为帧数
% plot(adcdata(100,:));
% IF_FFT1 = fft(adcdata, [], 2);
% IF_FFT1 = fftshift(IF_FFT1, 2);
% IF_FFT1 = IF_FFT1(:, Ns/2+1 : Ns);
% IF_FFT2 = fft(IF_FFT1, [], 1);
% IF_FFT2 = fftshift(IF_FFT2, 1);
% IF_FFT2(Np/2:Np/2+2,:) = 0;%去直流分量
% figure;
% imagesc((0:Ns/2-1)*dr,(-Np/2+1:Np/2)*dv,abs(IF_FFT2))
% xlabel('距离(m)');
% ylabel('速度(m/s)');
% end
% 示例：绘制第1个脉冲下4个通道的波形
% figure;
% hold on;
% for ch = 1:Nc
% adcdata = squeeze(raw(ch, :, 8));
% fftdata = fft(adcdata);
% fftdata = fftdata(1:Ns/2);
% fftdata(1:2)=0;
% plot((1:Ns/2)*dr,abs(fftdata), colors(ch), 'LineWidth', 1.5);
% end
% legend('CH1', 'CH2', 'CH3', 'CH4');
% title(['文件:adcdata ', num2str(fidx), ' 第1脉冲4通道波形']);
% xlabel('距离(m)'); ylabel('幅度');
% grid on;
% end
% 参数设置
% fs = 1.5e6;        % 采样率 1 MHz
% f_sig = 1.98e6;     % 信号频率 2 MHz（高于采样率）
% N = 384;        % 采样点数
% t = (0:N-1)/fs;  % 时间轴
% 
% % 模拟信号（2 MHz 正弦波）
% x = cos(2*pi*f_sig*t);
% 
% % 计算FFT
% X = fftshift(fft(x));
% X_mag = abs(X)/N;  % 幅度归一化
% f = (-N/2:N/2-1)*(fs/N);  % 频率轴
% 
% % 绘图（只看前半部分）
% figure;
% plot(f*3e8/2/(50e6/260e-6), X_mag);
% xlabel('频率 (Hz)');
% ylabel('幅度 (dB)');
% title('1MHz采样采2MHz信号的FFT结果');
% grid on;

