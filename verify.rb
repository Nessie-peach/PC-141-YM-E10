require "matrix"

def verify(condition, message)
  raise message unless condition
end

def gram(left, right, shift = 0, power = 2)
  Matrix.build(left.size, right.size) do |i, j|
    Rational(1, 1) / (left[i] + right[j] + shift)**power
  end
end

def positive_form(matrix, label)
  verify(matrix.symmetric?, "#{label} 的矩阵不对称")
  (1..matrix.row_count).each do |n|
    verify(matrix.minor(0, n, 0, n).determinant > 0, "#{label} 的第 #{n} 个顺序主子式未通过")
  end
end

def adaptive_nodes(reading)
  first = reading.call(0) >= Rational(17, 16) ? Rational(2, 7) : Rational(1, 4)
  second = reading.call(first) > Rational(21, 20) ? Rational(2, 3) : Rational(3, 4)
  last = reading.call(second) < Rational(21, 20) ? 1 : Rational(5, 6)
  [0, first, second, last]
end

def check_case(label, budget, mode, times = nil)
  size = 6 * budget
  rates = (1..size).map { |j| Rational(9, 4) + Rational(j, 2 * (size + 1)) }
  verify(2 * rates.sum == 5 * size, "固定指数之和")
  kernel = gram(rates, rates)
  covariance = kernel.inverse
  verify(covariance * kernel == Matrix.identity(size), "Gram 逆矩阵")
  scale = 5 * size
  # 直接用场协方差求反射关联函数。时间和能量均已无量纲化。
  background = lambda do |s|
    field_sum = gram(rates, rates, s).hadamard_product(covariance).to_a.flatten.sum
    1 + Rational(1, 1) / (4 + s)**2 + field_sum / scale**2
  end
  times = adaptive_nodes(background) if mode == :adaptive
  verify(times.size == budget && times.all? { |s| s.between?(0, 1) }, "时间窗")
  nodes = times.uniq
  probes = nodes.map { |s| 2 + s }
  count = nodes.size
  ones = Vector.elements(Array.new(count, 1))
  measure = gram(probes, probes)
  unweighted = gram(probes, probes, 0, 1)
  verify(ones.inner_product(unweighted.inverse * ones) == 2 * probes.sum, "端点评价范数")
  cross = gram(probes, rates)
  projected = cross * covariance * cross.transpose
  positive_form(projected - measure * Rational(3, 4), "投影下界")
  coefficients = covariance * cross.transpose * (projected.inverse * ones)
  verify(cross * coefficients == ones, "时刻插值")
  norm_squared = coefficients.inner_product(kernel * coefficients)
  verify(norm_squared <= 49 * budget**2, "插值函数范数")
  verify(norm_squared / (14 * budget)**2 <= Rational(1, 4), "场协方差的 Schur 补")
  delta = Rational(1, 210 * budget**2)
  readings = [-1, 1].map do |sign|
    weight = 1 - sign * delta
    verify(weight > 0, "零能权重")
    # 独立组合 F 与所有 Y 的协方差分量，不调用上面的背景函数。
    mixed = coefficients * Rational(sign, 14 * budget)
    blocks = Matrix.vstack(Matrix.hstack(Matrix[[1]], Matrix.row_vector(mixed.to_a)),
                           Matrix.hstack(Matrix.column_vector(mixed.to_a), covariance))
    factors = [1] + Array.new(size, Rational(1, scale))
    labels = [2] + rates
    reading = lambda do |s|
      mass = gram(labels, labels, s).hadamard_product(blocks)
      weight + (Vector.elements(factors).inner_product(mass * Vector.elements(factors)))
    end
    initial = reading.call(0)
    verify(initial == 1 + Rational(1, 16) + Rational(1, 25 * size), "零时刻归一化") if nodes.include?(0)
    verify(initial.between?(weight, 2), "总权重")
    verify(adaptive_nodes(reading) == times, "自适应采样记录") if mode == :adaptive
    times.each { |s| verify(reading.call(s) == background.call(s), "抵消失败，时刻 #{s}") }
    reading
  end
  if mode == :noise
    uniform = Rational(budget + 1, 2**(budget + 2)) * Rational(3, 4)**(budget - 1)
    verify(nodes.size == budget && nodes.first == 0, "插值节点数")
    verify(nodes.drop(1).all? { |s| s.between?(Rational(1, 4), Rational(3, 4)) }, "余项范围")
    verify(uniform <= Rational(1, 2**budget), "一致误差界")
    (0..8).each do |i|
      s = Rational(i, 8)
      readings.each { |r| verify((r.call(s) - background.call(s)).abs <= uniform, "误差抽查") }
    end
    puts "全窗解析余项上界 #{uniform}，另核对 9 个有理时刻。"
  end
  # 两个模型在指定节点以外确有差别。
  verify(readings[0].call(Rational(1, 11)) != readings[1].call(Rational(1, 11)), "窗内区分点")
  puts "#{label}通过，s = #{times.join(', ')}，零能权重之差为 #{2 * delta}。"
end

verify(3 * 17**2 < 32**2 && 2 * 17**2 < 64**2, "投影估计的首项及递减性")
verify(Rational(6**2 * 4, 3) < 7**2, "插值常数")
verify(Rational(8, 5)**3 > 4 && Rational(9, 4) * Rational(8, 5) * 3**4 * 4**2 + 256 < 5000,
       "上界常数")
puts "YM-E10 作者自检，采用 Ruby Matrix 与 Rational，所有读数均乘以 T²。"
check_case("窗口端点", 2, :exact, [0, 1])
check_case("非等距时刻", 3, :exact, [0, Rational(1, 7), Rational(5, 6)])
check_case("仅取正时刻", 3, :exact, [Rational(1, 9), Rational(1, 2), Rational(4, 5)])
check_case("相距 10⁻¹² 的时刻", 4, :exact, [0, Rational(1, 2), Rational(1, 2) + Rational(1, 10**12), 1])
check_case("重复时刻", 4, :exact, [0, Rational(1, 3), Rational(1, 3), Rational(2, 3)])
check_case("自适应选点", 4, :adaptive)
check_case("有界读数误差", 4, :noise, [0, Rational(3, 8), Rational(1, 2), Rational(5, 8)])
