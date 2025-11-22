set term wxt size 1200,750 title 'LIDAR Gorsellestirme';
set size ratio -1;
set grid lc rgb '#d0d0d0';
set border lc rgb '#606060';
set tmargin 5; set rmargin 24; set key spacing 1.2;
set xlabel 'X (m)'; set ylabel 'Y (m)';
set object circle at 0,0 size 1 fc rgb '#000000' fs transparent solid 0.06 noborder;
set object circle at 0,0 size 2 fc rgb '#000000' fs transparent solid 0.05 noborder;
set object circle at 0,0 size 3 fc rgb '#000000' fs transparent solid 0.04 noborder;
set object 100 polygon from 0,0 to 2.59808,-1.5 to 2.59808,1.5 fc rgb '#000000' fs transparent solid 0.06 noborder
plot \
  'all_points.dat' with points pt 7 ps 0.55 lc rgb '#c7d3e0' title 'Gecerli Noktalar',\
  'robot.dat'      with points pt 2 ps 2    lc rgb 'red'      title 'Robot (0,0)',\
  'line_0.dat' with points pt 7 ps 1.2 lc rgb '#1f77b4' title 'd0 (' . sprintf('%d',89) . ' nokta)',\
  'line_0.dat' with lines  lw 2   lc rgb '#1f77b4' notitle,\
  'line_1.dat' with points pt 7 ps 1.2 lc rgb '#ff7f0e' title 'd1 (' . sprintf('%d',49) . ' nokta)',\
  'line_1.dat' with lines  lw 2   lc rgb '#ff7f0e' notitle,\
  'line_2.dat' with points pt 7 ps 1.2 lc rgb '#2ca02c' title 'd2 (' . sprintf('%d',45) . ' nokta)',\
  'line_2.dat' with lines  lw 2   lc rgb '#2ca02c' notitle,\
  'line_3.dat' with points pt 7 ps 1.2 lc rgb '#9467bd' title 'd3 (' . sprintf('%d',31) . ' nokta)',\
  'line_3.dat' with lines  lw 2   lc rgb '#9467bd' notitle,\
  'line_4.dat' with points pt 7 ps 1.2 lc rgb '#d62728' title 'd4 (' . sprintf('%d',29) . ' nokta)',\
  'line_4.dat' with lines  lw 2   lc rgb '#d62728' notitle,\
  'line_5.dat' with points pt 7 ps 1.2 lc rgb '#1f77b4' title 'd5 (' . sprintf('%d',19) . ' nokta)',\
  'line_5.dat' with lines  lw 2   lc rgb '#1f77b4' notitle,\
  'line_6.dat' with points pt 7 ps 1.2 lc rgb '#ff7f0e' title 'd6 (' . sprintf('%d',16) . ' nokta)',\
  'line_6.dat' with lines  lw 2   lc rgb '#ff7f0e' notitle,\
  'line_7.dat' with points pt 7 ps 1.2 lc rgb '#2ca02c' title 'd7 (' . sprintf('%d',12) . ' nokta)',\
  'line_7.dat' with lines  lw 2   lc rgb '#2ca02c' notitle,\
  'intersections.dat' with points pt 1 ps 2 lc rgb 'black' title 'Matematiksel Kesisimler',\
  'cluster_labels.dat' using 1:2:3 with labels boxed tc rgb 'green' notitle,\
  'endpoints.dat' with points pt 6 ps 1.6 lc rgb 'black' notitle;
set term pngcairo size 1400,900;
set output sprintf('lidar_%s.png', strftime('%Y%m%d_%H%M%S', time(0)));
replot; set output; set term wxt;