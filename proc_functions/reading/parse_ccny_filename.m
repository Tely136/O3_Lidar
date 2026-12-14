function date = parse_ccny_filename(file)
    % o3_processed_20230330.mat
    [~,name] = fileparts(file);
    
    pat = digitsPattern(8);
    
    date = NaT(1,length(file));
    for i = 1:length(file)    
        date(i) = datetime(extract(name(i),pat), InputFormat="uuuuMMdd");
    end
end