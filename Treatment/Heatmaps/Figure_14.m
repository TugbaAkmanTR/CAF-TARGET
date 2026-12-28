close all
clear
% Data 
% Load MAT files
data0110 = load('High_dose_constant_E2_results_r0p33333_strc50_t045.mat', ...
    'J1high');
data0111 = load('High_dose_constant_E2_results_r0p33333_strc99_t045.mat', ...
    'J1high');
data0112 = load('High_dose_E2_results_r0p33333_t045.mat', ...
    'J1high');
data0113 = load('High_dose_constant_E2_results_r0p33333_strc50_t045.mat', ...
    'J2high');
data0114 = load('High_dose_constant_E2_results_r0p33333_strc99_t045.mat', ...
    'J2high');
data0115 = load('High_dose_E2_results_r0p33333_t045.mat', ...
    'J2high');
data0116 = load('High_dose_constant_E2_results_r0p33333_strc50_t045.mat', ...
    'Jhigh');
data0117 = load('High_dose_constant_E2_results_r0p33333_strc99_t045.mat', ...
    'Jhigh');
data0118 = load('High_dose_E2_results_r0p33333_t045.mat', ...
    'Jhigh');
% Low dose
data01103 = load('Low_dose_constant_E2_results_r0p33333_strc50_t045.mat', ...
    'J1low');
data01113 = load('Low_dose_constant_E2_results_r0p33333_strc99_t045.mat', ...
    'J1low');
data01123 = load('Low_dose_E2_results_r0p33333_t045.mat', ...
    'J1low');
data01133 = load('Low_dose_constant_E2_results_r0p33333_strc50_t045.mat', ...
    'J2low');
data01143 = load('Low_dose_constant_E2_results_r0p33333_strc99_t045.mat', ...
    'J2low');
data01153 = load('Low_dose_E2_results_r0p33333_t045.mat', ...
    'J2low');
data01163 = load('Low_dose_constant_E2_results_r0p33333_strc50_t045.mat', ...
    'Jlow');
data01173 = load('Low_dose_constant_E2_results_r0p33333_strc99_t045.mat', ...
    'Jlow');
data01183 = load('Low_dose_E2_results_r0p33333_t045.mat', ...
    'Jlow');
% Med dose
data01102 = load('Med_dose_constant_E2_results_r0p33333_strc50_t045.mat', ...
    'J1med');
data01112 = load('Med_dose_constant_E2_results_r0p33333_strc99_t045.mat', ...
    'J1med');
data01122 = load('Med_dose_E2_results_r0p33333_t045.mat', ...
    'J1med');
data01132 = load('Med_dose_constant_E2_results_r0p33333_strc50_t045.mat', ...
    'J2med');
data01142 = load('Med_dose_constant_E2_results_r0p33333_strc99_t045.mat', ...
    'J2med');
data01152 = load('Med_dose_E2_results_r0p33333_t045.mat', ...
    'J2med');
data01162 = load('Med_dose_constant_E2_results_r0p33333_strc50_t045.mat', ...
    'Jmed');
data01172 = load('Med_dose_constant_E2_results_r0p33333_strc99_t045.mat', ...
    'Jmed');
data01182 = load('Med_dose_E2_results_r0p33333_t045.mat', ...
    'Jmed');

%%Heatmap 
% Allocate
tem = zeros(5,3,3,3);
V = tem;

% High
tem(:,1,1,1) = data0110.J1high';%const50
tem(:,2,1,1) = data0113.J2high';%const50
tem(:,3,1,1) = data0116.Jhigh';%const50
tem(:,1,2,1) = data0111.J1high';%const99
tem(:,2,2,1) = data0114.J2high';%const99
tem(:,3,2,1) = data0117.Jhigh';%const99
tem(:,1,3,1) = data0112.J1high';%opt
tem(:,2,3,1) = data0115.J2high';%opt
tem(:,3,3,1) = data0118.Jhigh';%opt

%Low
tem(:,1,1,3) = data01103.J1low';%const50
tem(:,2,1,3) = data01133.J2low';%const50
tem(:,3,1,3) = data01163.Jlow';%const50
tem(:,1,2,3) = data01113.J1low';%const99
tem(:,2,2,3) = data01143.J2low';%const99
tem(:,3,2,3) = data01173.Jlow';%const99
tem(:,1,3,3) = data01123.J1low';%opt
tem(:,2,3,3) = data01153.J2low';%opt
tem(:,3,3,3) = data01183.Jlow';%opt

%Med
tem(:,1,1,2) = data01102.J1med';%const50
tem(:,2,1,2) = data01132.J2med';%const50
tem(:,3,1,2) = data01162.Jmed';%const50
tem(:,1,2,2) = data01112.J1med';%const99
tem(:,2,2,2) = data01142.J2med';%const99
tem(:,3,2,2) = data01172.Jmed';%const99
tem(:,1,3,2) = data01122.J1med';%opt
tem(:,2,3,2) = data01152.J2med';%opt
tem(:,3,3,2) = data01182.Jmed';%opt

%
V=tem;
%%

r_values = [1/3];
r_labels = {'1/3'};

treatment_choice = {'50% inhibition','99% inhibition','Optimal'};

start_times = [1 2 3];

treatment_names = {'Type I', 'Type II', 'Type III', ...
    'Type I+III', 'Type II+III'};

dose_names = {'High dose of E2', 'Medium dose of E2', ...
    'Low dose of E2'};

Jparts = {'J_1', 'J_2', 'J'};

figure('Color','w','Position',[100 100 1200 1100]);

% Colour limits
cmin = min(V(:));
cmax = max(V(:));

t = tiledlayout(3,3,'TileSpacing','compact', ...
    'Padding','compact');

for i = 1:3
    for j = 1:3

        ax = nexttile;

        % Extract data 5 x 3
        data = V(:,:,i,j);

        % Plot heatmap
        imagesc(ax, 1:3, 1:5, data);

        % Colour
        clim(ax,[cmin cmax]);

        % Axis
        set(ax,'YDir','normal');
        xticks(ax,1:3);
        xticklabels(ax,Jparts);
        yticks(ax,1:5);
        yticklabels(ax,treatment_names);

        %xlabel(ax,'Parts of J');
        ylabel(ax,'Treatment types');

       % title(ax, {treatment_choice{i}, dose_names{j}}, ...
        %    'FontWeight','bold', 'FontSize',10);

        set(ax,'FontSize',9);
        axis(ax,'tight');

        % Print the values on each cell
        hold(ax,'on');


        % Find and highlight all minimum values in each column
        for col = 1:3

            roundedData = round(data(:,col), 2);

            minVal = min(roundedData);
            minRows = find(roundedData == minVal);

            for k = 1:length(minRows)

                rectangle(ax, ...
                    'Position',[start_times(col)-0.5, minRows(k)-0.5, 1, 1], ...
                    'EdgeColor','r', ...
                    'LineWidth',2.5);

            end
        end

        for row = 1:5
            for col = 1:3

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
%     ['Comparison of the values of J_1, J_2 and J ', ...
%     'under high, medium and low E2 conditions in case of r = ',r_labels{1}], ['for t_{treatment} = 45']}, ...
%     'FontSize',18, ...
%     'FontWeight','bold');

