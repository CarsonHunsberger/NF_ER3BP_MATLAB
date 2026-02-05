function result = cellmateval(cellmat,x)

[s1, s2] = size(cellmat);
% result = mp(zeros(s1,s2));
result = (zeros(s1,s2));
for jj=1:s1
    for kk=1:s2
        if ~isempty(cellmat{jj,kk})
            result(jj,kk) = celleval(cellmat{jj,kk},x);
        end
    end
end
end