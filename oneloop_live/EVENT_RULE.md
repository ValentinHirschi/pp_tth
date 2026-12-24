# From momenta to one exact event

1. Five momenta [E, px, py, pz]: beams p1, p2 incoming; top, antitop, Higgs boson outgoing. Numbers are read into 768 bits; 173.3 as text is 1733/10.
2. The three-momenta of top and antitop and the directions of both beams are kept as given.
3. Energies of top and antitop: E = sqrt(p^2 + m_t^2). Beams: E = |p|.
4. Q = p1 + p2, K = top + antitop. Both beams are multiplied by f = (Q.K + sqrt((Q.K)^2 - Q^2 (K^2 - m_H^2))) / Q^2.
5. Higgs boson = f Q - K; it is then on its shell, and momentum is conserved.
6. Misfit: the largest change of a component, divided by the largest energy. It is an error of the input; above 1e-9 the event is refused.
7. s = 2 p1.p2 / m_t^2 and t_ij = 1 - 2 p_i.p_j / m_t^2 for i = 1, 2 and j = 3 (top), 4 (antitop).
8. Each is rounded to D decimals (60 unless `--decimals` says otherwise) and written as a reduced fraction n/d; a whole number is n/1.
9. sign = 1 or -1: sign of p1.(top x antitop) in the rest frame of the beams. An event in one plane has none and is refused.
10. Line: `NL1v1 s t13 t14 t23 t24 sign`. Back: beams along z, top with px > 0 and py = 0, antitop with the sign of 9 for py. The masses are given beside the line.
