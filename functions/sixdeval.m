function result = sixdeval(x,cell)
x=x';
result = zeros(size(x));
for k=1:6
    result(:,k) = real(celleval(cell{k},x));
end
result(7) = x(7);
result = result';