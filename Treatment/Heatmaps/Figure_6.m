close all

% Data for constant treatment - %99 inhibition
% Load MAT files
data011 = load('High_dose_constant_E2_results_r0p33333_strc99_t045.mat', ...
               'pct_change_high');
data012 = load('High_dose_constant_E2_results_r0p33333_strc99_t050.mat', ...
               'pct_change_high');

data014 = load('High_dose_constant_E2_results_r1_strc99_t045.mat', ...
               'pct_change_high');
data015 = load('High_dose_constant_E2_results_r1_strc99_t050.mat', ...
               'pct_change_high');

data017 = load('High_dose_constant_E2_results_r2_strc99_t045.mat', ...
               'pct_change_high');
data018 = load('High_dose_constant_E2_results_r2_strc99_t050.mat', ...
               'pct_change_high');

data020 = load('High_dose_constant_E2_results_r4_strc99_t045.mat', ...
               'pct_change_high');
data021 = load('High_dose_constant_E2_results_r4_strc99_t050.mat', ...
               'pct_change_high');

% Low dose
data051 = load('Low_dose_constant_E2_results_r0p33333_strc99_t045.mat', ...
              'pct_change_low');
data052 = load('Low_dose_constant_E2_results_r0p33333_strc99_t050.mat', ...
               'pct_change_low');

data054 = load('Low_dose_constant_E2_results_r1_strc99_t045.mat', ...
               'pct_change_low');
data055 = load('Low_dose_constant_E2_results_r1_strc99_t050.mat', ...
               'pct_change_low');

data057 = load('Low_dose_constant_E2_results_r2_strc99_t045.mat', ...
               'pct_change_low');
data058 = load('Low_dose_constant_E2_results_r2_strc99_t050.mat', ...
               'pct_change_low');

data060 = load('Low_dose_constant_E2_results_r4_strc99_t045.mat', ...
               'pct_change_low');
data061 = load('Low_dose_constant_E2_results_r4_strc99_t050.mat', ...
               'pct_change_low');

% Med dose
data031 = load('Med_dose_constant_E2_results_r0p33333_strc99_t045.mat', ...
              'pct_change_med');
data032 = load('Med_dose_constant_E2_results_r0p33333_strc99_t050.mat', ...
               'pct_change_med');

data034 = load('Med_dose_constant_E2_results_r1_strc99_t045.mat', ...
               'pct_change_med');
data035 = load('Med_dose_constant_E2_results_r1_strc99_t050.mat', ...
               'pct_change_med');

data037 = load('Med_dose_constant_E2_results_r2_strc99_t045.mat', ...
               'pct_change_med');
data038 = load('Med_dose_constant_E2_results_r2_strc99_t050.mat', ...
               'pct_change_med');

data040 = load('Med_dose_constant_E2_results_r4_strc99_t045.mat', ...
               'pct_change_med');
data041 = load('Med_dose_constant_E2_results_r4_strc99_t050.mat', ...
               'pct_change_med');

% Allocate
tem = zeros(5,2,4,3);
V = tem;

% First matrix in the heatmap
% High
tem(:,1,1,1) = data011.pct_change_high';
tem(:,2,1,1) = data012.pct_change_high';
tem(:,1,2,1) = data014.pct_change_high';
tem(:,2,2,1) = data015.pct_change_high';
tem(:,1,3,1) = data017.pct_change_high';
tem(:,2,3,1) = data018.pct_change_high';
tem(:,1,4,1) = data020.pct_change_high';
tem(:,2,4,1) = data021.pct_change_high';

%Low
tem(:,1,1,3) = data051.pct_change_low';
tem(:,2,1,3) = data052.pct_change_low';
tem(:,1,2,3) = data054.pct_change_low';
tem(:,2,2,3) = data055.pct_change_low';
tem(:,1,3,3) = data057.pct_change_low';
tem(:,2,3,3) = data058.pct_change_low';
tem(:,1,4,3) = data060.pct_change_low';
tem(:,2,4,3) = data061.pct_change_low';

%Med
tem(:,1,1,2) = data031.pct_change_med';
tem(:,2,1,2) = data032.pct_change_med';
tem(:,1,2,2) = data034.pct_change_med';
tem(:,2,2,2) = data035.pct_change_med';
tem(:,1,3,2) = data037.pct_change_med';
tem(:,2,3,2) = data038.pct_change_med';
tem(:,1,4,2) = data040.pct_change_med';
tem(:,2,4,2) = data041.pct_change_med';

V=tem;
%%

r_values = [1/3, 1, 2, 4];
r_labels = {'1/3', '1', '2', '4'};

start_times = [45 50];

treatment_names = {'Type I', 'Type II', 'Type III', ...
    'Type I+III', 'Type II+III'};

dose_names = {'High dose of E2', 'Medium dose of E2', ...
    'Low dose of E2'};

figure('Color','w','Position',[100 100 1200 1100]);

% Colour limits
cmin = min(V(:));
cmax = max(V(:));

t = tiledlayout(4,3,'TileSpacing','compact', ...
    'Padding','compact');

for i = 1:4
    for j = 1:3

        ax = nexttile;

        % Extract data 5 x 3
        data = V(:,:,i,j);

        % Plot heatmap
        imagesc(ax, start_times, 1:5, data);

        % Colour 
        clim(ax,[cmin cmax]);

        % Axis 
        set(ax,'YDir','normal');
        xticks(ax,start_times);
        yticks(ax,1:5);
        yticklabels(ax,treatment_names);

        xlabel(ax,'Treatment initiation day');
        ylabel(ax,'Treatment types');

       % title(ax, {['r = ',r_labels{i}], dose_names{j}}, ...
        %    'FontWeight','bold', 'FontSize',10);

        set(ax,'FontSize',9);
        axis(ax,'tight');

        % Print the values on each cell
        hold(ax,'on');

        % Find and highlight all minimum values in each column
        for col = 1:2

            roundedData = round(data(:,col), 2);

            maxVal = max(roundedData);
            maxRows = find(roundedData == maxVal);

            for k = 1:length(maxRows)

                rectangle(ax, ...
                    'Position',[start_times(col)-0.5, maxRows(k)-0.5, 1, 1], ...
                    'EdgeColor','r', ...
                    'LineWidth',2.5);

            end
        end

        for row = 1:5
            for col = 1:2

                value = data(row,col);

                %Black/white depending on the value 
                if value > (cmin+cmax)/2
                    txtColor = 'w';
                else
                    txtColor = 'k';
                end

                text(ax,start_times(col),row, ...
                    sprintf('%.2f',value), ...
                    'HorizontalAlignment','center', ...
                    'VerticalAlignment','middle', ...
                    'FontSize',9, ...
                    'FontWeight','bold', ...
                    'Color',txtColor);

            end
        end

        hold(ax,'off');

    end
end

% Colour bar
cb = colorbar;
cb.Layout.Tile = 'east';

colormap(sky);

drawnow
ax = findall(gcf, 'Type', 'axes', 'Visible', 'on');
pos = vertcat(ax.Position);
[~, order] = sortrows([-round(pos(:,2),2), round(pos(:,1),2)]);
ax = ax(order);

for k = 1:numel(ax)
    text(ax(k), -0.22, 1.10, [char('a'+k-1) ')'], ...
        'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold')
end


% title(t, { ...
%     'Constant treatment - 99% inhibition', ...
%     'Percentage reduction of final tumour volume relative to the untreated endpoint', ...
%     'across different treatments'}, ...
%     'FontSize',18, ...
%     'FontWeight','bold');
