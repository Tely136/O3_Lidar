function date = parse_glass_filename(file)
    % groundbased_lidar.o3_ccny001_hires.glass.1.1_new.york.ny_20250911t143717z_20250911t215256z_001
    [~,name] = fileparts(file);
    
    pat = digitsPattern(8) + "t" + digitsPattern(6) + "z_" + digitsPattern(8) + "t" + digitsPattern(6) + "z";
    
    date = NaT(1,length(file));
    for i = 1:length(file)
        dates = extract(name(i),pat);
        dates = strsplit(dates,"_");
        dates = datetime(dates(1), InputFormat="uuuuMMdd't'HHmmss'z'");
    
        date(i) = datetime(year(dates), month(dates), day(dates));
    end
end