function manual_SWR_annotator(voltage, time, Fs)
% MANUAL_SWR_ANNOTATOR
% Interactive GUI to manually annotate SWR intervals by inspecting
% 1-second segments across LFP, Ripple (100–250 Hz), SW (1–10 Hz), and spectrogram.
%
% OUTPUT (on Save):
%   A file chooser saves a struct:
%     SWR_Manual.voltage           = (row vector) LFP used
%     SWR_Manual.time              = (row vector) same length as voltage
%     SWR_Manual.Fs                = sampling rate
%     SWR_Manual.params            = filter params, segment length
%     SWR_Manual.intervals_time    = [N x 2] start/end times (same units as `time`)
%     SWR_Manual.intervals_idx     = [N x 2] start/end indices (1-based)
%
% Usage:
% load('Segment_Voltage_Time_Window.mat')
% manual_SWR_annotator(Segment.voltage,Segment.time,1000)

%% --- sanity checks
assert(isvector(voltage) && isvector(time), 'voltage and time must be vectors.');
voltage = voltage(:)'; % make row
time    = time(:)';    % make row
assert(numel(voltage)==numel(time), 'voltage and time must have same length.');

N = numel(voltage);

% Decide time units (ms vs s) by heuristic:
% If the last time is > 1000 * total_seconds, user likely stored ms already.
total_seconds = (N-1)/Fs;
time_span = time(end) - time(1);
time_is_ms = time_span > 5 * total_seconds; % crude but practical
if time_is_ms
    time_units = 'ms';
    units_per_second = 1000;
else
    time_units = 's';
    units_per_second = 1;
end

%% --- filters (match your detector)
ripple_filterOrder = 4; ripple_band = [100 250];
SW_filterOrder     = 1; SW_band     = [  1  10];
nyq = Fs/2;
[br, ar]  = butter(ripple_filterOrder, ripple_band/nyq, 'bandpass');
[bsw, asw]= butter(SW_filterOrder,     SW_band/nyq,     'bandpass');

% Low-pass for visualization of LFP (optional; 300 Hz)
[bLP,aLP] = butter(4, 300/nyq, 'low');

% Precompute full filtered signals (keeps GUI snappy)
LFPviz   = filtfilt(bLP, aLP, double(voltage));
Ripple   = filtfilt(br, ar, double(voltage));
SWsig    = filtfilt(bsw,asw, double(voltage));

% --- FIXED AXES: Compute global y-limits for all segments ---
LFP_max    = max(abs(LFPviz));
RIP_max    = max(abs(Ripple));
SW_max     = max(abs(SWsig));

% Avoid degenerate zero ranges
if LFP_max == 0, LFP_max = 1; end
if RIP_max == 0, RIP_max = 1; end
if SW_max  == 0, SW_max  = 1; end

LFP_ylim   = [-100  100];
RIP_ylim   = [-100  100];
SW_ylim    = [-100  100];

%% --- GUI state
seg_seconds = 2;               % 2-second pages
seg_len     = seg_seconds*Fs;  % samples per segment
num_segs    = max(1, ceil(N/seg_len));
seg_idx     = 1;               % current segment (1-based)

sel_idx = [];   % [start_idx end_idx] (absolute indices)
store_idx = []; % accumulated [start_idx end_idx]
store_time= []; % accumulated [start_time end_time]
store_dur=[];   % accumulated duration

%% --- figure & layout
fig = figure('Name','Manual SWR Annotator','NumberTitle','off', ...
    'Color','w','Units','normalized','Position',[0.05 0.05 0.9 0.85]);

% Panels
plotPanel   = uipanel('Parent',fig,'Units','normalized','Position',[0.02 0.10 0.70 0.88],'BorderType','none');
ctrlPanel   = uipanel('Parent',fig,'Units','normalized','Position',[0.74 0.10 0.24 0.88],'Title','Controls');

% Axes (stacked)
axLFP   = axes('Parent',plotPanel,'Units','normalized','Position',[0.08 0.76 0.88 0.20]);
axRip   = axes('Parent',plotPanel,'Units','normalized','Position',[0.08 0.53 0.88 0.20]);
axSW    = axes('Parent',plotPanel,'Units','normalized','Position',[0.08 0.30 0.88 0.20]);
axSpec  = axes('Parent',plotPanel,'Units','normalized','Position',[0.08 0.07 0.88 0.20]);

% Controls
uicontrol(ctrlPanel,'Style','text','String','Segment Controls','FontWeight','bold',...
    'Units','normalized','Position',[0.05 0.93 0.90 0.04],'BackgroundColor','w');

btnPrev = uicontrol(ctrlPanel,'Style','pushbutton', ...
    'String', sprintf('<< Prev (%g s)', seg_seconds), ...
    'Units','normalized','Position',[0.05 0.88 0.42 0.05], ...
    'Callback', @(s,e)prevSeg());

btnNext = uicontrol(ctrlPanel,'Style','pushbutton', ...
    'String', sprintf('Next (%g s) >>', seg_seconds), ...
    'Units','normalized','Position',[0.53 0.88 0.42 0.05], ...
    'Callback', @(s,e)nextSeg());

uicontrol(ctrlPanel,'Style','text','String','Jump to segment:',...
    'Units','normalized','Position',[0.05 0.82 0.42 0.04],'BackgroundColor','w');
editSeg = uicontrol(ctrlPanel,'Style','edit','String','1',...
    'Units','normalized','Position',[0.53 0.82 0.20 0.05],'Callback',@(s,e)jumpSeg());
uicontrol(ctrlPanel,'Style','text','String',['/ ' num2str(num_segs)],...
    'Units','normalized','Position',[0.75 0.82 0.20 0.05],'BackgroundColor','w');

% Selection inputs
uicontrol(ctrlPanel,'Style','text','String',['Select on LFP (2 clicks) or type times (' time_units '):'],...
    'Units','normalized','Position',[0.05 0.74 0.90 0.04],'BackgroundColor','w');

uicontrol(ctrlPanel,'Style','text','String',['Start (' time_units '):'],...
    'Units','normalized','Position',[0.05 0.69 0.40 0.04],'BackgroundColor','w');
editStart = uicontrol(ctrlPanel,'Style','edit','String','',...
    'Units','normalized','Position',[0.53 0.69 0.42 0.05]);

uicontrol(ctrlPanel,'Style','text','String',['End (' time_units '):'],...
    'Units','normalized','Position',[0.05 0.63 0.40 0.04],'BackgroundColor','w');
editEnd = uicontrol(ctrlPanel,'Style','edit','String','',...
    'Units','normalized','Position',[0.53 0.63 0.42 0.05]);

btnUseClicks = uicontrol(ctrlPanel,'Style','pushbutton','String','Use Two Clicks on LFP',...
    'Units','normalized','Position',[0.05 0.56 0.90 0.05], 'Callback',@(s,e)startClickMode());

btnAdd = uicontrol(ctrlPanel,'Style','pushbutton','String','Add SWR (append)',...
    'Units','normalized','Position',[0.05 0.49 0.90 0.05], 'Callback',@(s,e)addInterval());

btnDel = uicontrol(ctrlPanel,'Style','pushbutton','String','Delete Last',...
    'Units','normalized','Position',[0.05 0.43 0.43 0.05], 'Callback',@(s,e)delLast());

btnClr = uicontrol(ctrlPanel,'Style','pushbutton','String','Clear All',...
    'Units','normalized','Position',[0.52 0.43 0.43 0.05], 'Callback',@(s,e)clearAll());

% Table of intervals (times)
uicontrol(ctrlPanel,'Style','text','String','Saved SWR intervals (times):',...
    'Units','normalized','Position',[0.05 0.37 0.90 0.04],'BackgroundColor','w','FontWeight','bold');
tbl = uitable(ctrlPanel,'Units','normalized','Position',[0.05 0.17 0.90 0.20],...
    'Data',{},'ColumnName',{['Start (' time_units ')'], ['End (' time_units ')'],['Duration (' time_units ')']},...
    'ColumnEditable',[false false false]);

% Save
btnSave = uicontrol(ctrlPanel,'Style','pushbutton','String','Save Annotations...', ...
    'Units','normalized','Position',[0.05 0.06 0.90 0.07],'BackgroundColor',[0.90 1.0 0.90],...
    'Callback',@(s,e)saveAll());

% Click selection state
clicks_needed = 0; clicked_times = [];

% Attach click handler on LFP
set(axLFP,'ButtonDownFcn',@(s,e)lfpClicked(e));
% Also make the line objects pass clicks to axes
% (We’ll reassign after plotting)

%% --- initial draw
drawSegment();

%% --- nested helpers

    function [i0,i1] = segBounds(si)
        i0 = (si-1)*seg_len + 1;
        i1 = min(si*seg_len, N);
    end

    function drawSegment()
        % Compute bounds
        [i0,i1] = segBounds(seg_idx);
        tseg = time(i0:i1);
        lfp  = LFPviz(i0:i1);
        rip  = Ripple(i0:i1);
        sw   = SWsig(i0:i1);

        % X label text
        xlab = ['Time (' time_units ')'];

        % LFP
        axes(axLFP); cla(axLFP);
        plot(axLFP, tseg, lfp, 'k','HitTest','off'); grid(axLFP,'on');
        title(axLFP, sprintf('LFP (Segment %d/%d)', seg_idx, num_segs));
        ylabel(axLFP,'uV');
        xlabel(axLFP,[]);
        set(axLFP,'XTickLabel',[]);
        ylim(axLFP, LFP_ylim);
        x1 = tseg(1);
        x2 = tseg(end);

        % Ripple
        axes(axRip); cla(axRip);
        plot(axRip, tseg, rip, 'HitTest','off'); grid(axRip,'on');
        title(axRip,'Ripple band (100–250 Hz)');
        ylabel(axRip,'uV'); xlabel(axRip,[]);
        set(axRip,'XTickLabel',[]);
        ylim(axRip, RIP_ylim);

        % SW
        axes(axSW); cla(axSW);
        plot(axSW, tseg, sw, 'HitTest','off'); grid(axSW,'on');
        title(axSW,'SW band (1–10 Hz)');
        ylabel(axSW,'uV'); xlabel(axSW,[]);
        set(axSW,'XTickLabel',[]);
        ylim(axSW, SW_ylim);

        set(axLFP,'XLim',[x1 x2]);
        set(axRip,'XLim',[x1 x2]);
        set(axSW, 'XLim',[x1 x2]);

        % Spectrogram (CWT)
        axes(axSpec); cla(axSpec);
        % show shorter freq range for clarity
        [wt,freq] = cwt(double(voltage(i0:i1)),'Morse',Fs,'FrequencyLimits',[0 300]);
        imagesc(axSpec, tseg, freq, 20*log10(abs(wt))); axis(axSpec,'xy');
        ylim(axSpec,[2 300]);
        colormap(axSpec, 'parula');
        title(axSpec,'Spectrogram (CWT, 0–300 Hz)');
        ylabel(axSpec,'Hz'); xlabel(axSpec,xlab);

        % Shade any current selection
        shadeSelection();
        shadeSavedIntervals(); 

        % Make axes catch clicks
        set(axLFP,'ButtonDownFcn',@(s,e)lfpClicked(e));
        % Also forward clicks when user clicks the plotted line
        ch = get(axLFP,'Children');
        set(ch,'HitTest','off'); % allows axes to get the click
        set(editSeg,'String',num2str(seg_idx));
    end

    function shadeSelection()
        % Shade current selection if within current segment
        if isempty(sel_idx), return; end
        [i0,i1] = segBounds(seg_idx);
        s = sel_idx(1); e = sel_idx(2);
        s = max(s,i0); e = min(e,i1);
        if s >= e, return; end
        tt = [time(s) time(e)];
        % Shade on all three timeseries axes
        axList = [axLFP axRip axSW];
        for ax = axList
            yl = ylim(ax);
            hold(ax,'on');
            patch(ax,[tt(1) tt(2) tt(2) tt(1)],[yl(1) yl(1) yl(2) yl(2)],...
                [1 0.9 0.7],'FaceAlpha',0.3,'EdgeColor','none','HitTest','off');
            hold(ax,'off');
        end
    end

    function startClickMode()
        clicks_needed = 2;
        clicked_times = [];
        set(fig,'Pointer','crosshair');
        uicontrol(editStart); % focus
    end

    function lfpClicked(e)
        % Only process if waiting for clicks
        if clicks_needed<=0, return; end
        pt = get(axLFP, 'CurrentPoint');  % [x y; x y]
        t_click = pt(1,1);                % in same units as 'time'
        clicked_times(end+1) = t_click; %#ok<AGROW>
        if numel(clicked_times)==1
            set(editStart,'String',num2str(t_click));
        elseif numel(clicked_times)==2
            set(editEnd,'String',num2str(t_click));
            clicks_needed = 0; set(fig,'Pointer','arrow');
            % Convert to indices (absolute)
            t0 = str2double(get(editStart,'String'));
            t1 = str2double(get(editEnd,'String'));
            commitSelectionFromTimes(t0,t1,true);
        end
    end

    function commitSelectionFromTimes(t0, t1, doShade)
        % Convert input times (same units as time vector) to nearest indices
        if isnan(t0) || isnan(t1), return; end
        if t1 < t0, [t0,t1] = deal(t1,t0); end
        % nearest indices
        s = nearestIndex(time, t0);
        e = nearestIndex(time, t1);
        s = max(1, min(N, s));
        e = max(1, min(N, e));
        if e <= s, return; end
        sel_idx = [s e];
        if doShade
            drawSegment(); % redraw with shading
        end
    end

    function idx = nearestIndex(tvec, tval)
        % assumes monotonically increasing tvec
        [~, idx] = min(abs(tvec - tval));
    end

    function addInterval()
        % If user typed times instead of clicks, convert now
        t0 = str2double(get(editStart,'String'));
        t1 = str2double(get(editEnd,'String'));
        if ~isnan(t0) && ~isnan(t1)
            commitSelectionFromTimes(t0,t1,false);
        end
        if isempty(sel_idx)
            warndlg('No selection to add. Click twice on LFP or type start/end.','No Selection');
            return;
        end
        s = sel_idx(1); e = sel_idx(2);
        store_idx  = [store_idx;  [s e]];             %#ok<AGROW>
        store_time = [store_time; [time(s) time(e)]]; %#ok<AGROW>
        store_dur  = [store_dur;  time(e) - time(s)]; %#ok<AGROW>
        set(tbl,'Data',[store_time store_dur]);
        % Clear text boxes for next entry
        set(editStart,'String',''); set(editEnd,'String','');
        sel_idx = [];
        drawSegment();
    end

    function delLast()
        if isempty(store_idx), return; end
        store_idx(end,:)  = [];
        store_time(end,:) = [];  
        store_dur(end,:)  = [];
        set(tbl,'Data',[store_time store_dur]);
        drawSegment();
    end

    function clearAll()
        store_idx  = [];
        store_time = [];
        store_dur  = [];
        set(tbl,'Data',[store_time store_dur]);
        sel_idx = [];
        drawSegment();
    end

    function prevSeg()
        if seg_idx>1
            seg_idx = seg_idx-1;
            drawSegment();
        end
    end

    function nextSeg()
        if seg_idx<num_segs
            seg_idx = seg_idx+1;
            drawSegment();
        end
    end

    function jumpSeg()
        v = str2double(get(editSeg,'String'));
        if isnan(v), return; end
        v = max(1, min(num_segs, round(v)));
        seg_idx = v;
        drawSegment();
    end

    function saveAll()
        S = struct();
        S.voltage        = voltage;
        S.time           = time;
        S.Fs             = Fs;
        S.params         = struct('ripple_band',ripple_band,'SW_band',SW_band,...
                                  'seg_seconds',seg_seconds,'time_units',time_units);
        S.intervals_time = store_time;
        S.intervals_idx  = store_idx;
        S.intervals_dur  = store_dur;     % [N x 1], same units as `time`
        [f,p] = uiputfile('SWR_Manual.mat','Save Annotations As...');
        if isequal(f,0), return; end
        save(fullfile(p,f), 'S');
        msgbox(sprintf('Saved %d intervals to:\n%s', size(store_time,1), fullfile(p,f)), ...
            'Saved','help');
    end

    function shadeSavedIntervals()
        if isempty(store_idx), return; end
        [i0,i1] = segBounds(seg_idx);
        axList = [axLFP axRip axSW];
        maxPatches = 100;  % cap for responsiveness
        drawn = 0;
        for k = 1:size(store_idx,1)
            if drawn >= maxPatches, break; end
            s = store_idx(k,1); e = store_idx(k,2);
            ss = max(s, i0); ee = min(e, i1);
            if ee <= ss, continue; end
            tt = [time(ss) time(ee)];
            for ax = axList
                yl = ylim(ax);
                hold(ax,'on');
                patch(ax,[tt(1) tt(2) tt(2) tt(1)],[yl(1) yl(1) yl(2) yl(2)], ...
                      [0.85 0.85 0.85], 'FaceAlpha',0.25, 'EdgeColor','none', 'HitTest','off');
                hold(ax,'off');
            end
            drawn = drawn + 1;
        end
    end

end
