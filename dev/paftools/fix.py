#!/usr/bin/env python3
"""Writes paftools.js with the bugs in `call` that mmhap does not copy put right, as the reference
for `mmhap call --paftools` (src/paftools.rs lists them).

    fix.py paftools.js fixed.js [--qstrand-only]

The coverage of a variant is counted afresh from every alignment, by brute force: slow, but it
shares nothing with mmhap's way of doing it. --qstrand-only makes only the one-line QSTRAND fix.
"""
import sys

js = open(sys.argv[1]).read()


def sub(old, new, n=1):
    global js
    assert js.count(old) == n, (js.count(old), old)
    js = js.replace(old, new)


# QSTRAND: the variant's own strand, not that of the alignment being read
sub("';QSTRAND=' + (rev? '-' : '+')", "';QSTRAND=' + o[10]")
if "--qstrand-only" not in sys.argv:
    # an indel at the first base: beside the base after it
    sub("""				v = [o[0], o[1], '.', ref + o[5].toUpperCase(), ref];
		}
""", """				v = [o[0], o[1], '.', ref + o[5].toUpperCase(), ref];
		} else {
			var ref = String.fromCharCode(fa[o[0]][o[2]]).toUpperCase();
			if (o[5] == '-') v = [o[0], 1, '.', ref, o[6].toUpperCase() + ref];
			else v = [o[0], 1, '.', o[5].toUpperCase() + ref, ref];
		}
""")
    # an insertion after the last base has that base before it
    sub("if (o[1] >= fa[o[0]].length)", "if (o[1] > fa[o[0]].length)")
    # coverage: read everything first, keep the alignments that count, and count over every base
    sub("""	while (file.readline(buf) >= 0) {
		var line = buf.toString();
		var m, t = line.split("\\t", 12);
		if (t.length < 12 || t[5] == '*') continue; // unmapped
		for (var i = 6; i <= 11; ++i)
			t[i] = parseInt(t[i]);
		if (t[10] < min_cov_len || t[11] < min_mapq) continue;
		//print(t[0], t[7], t[8], c1_start, c1_end);
""", """	var all_lines = [], on = {};
	while (file.readline(buf) >= 0) {
		var line = buf.toString();
		all_lines.push(line);
		var t = line.split("\\t", 12);
		if (t.length < 12 || t[5] == '*') continue;
		if (parseInt(t[10]) < min_cov_len || parseInt(t[11]) < min_mapq) continue;
		if (/\\ts1:i:/.test(line) && !/\\ts2:i:/.test(line)) continue;
		if (/\\ttp:A:[Si]/.test(line)) continue;
		if (on[t[5]] == null) on[t[5]] = [];
		on[t[5]].push([parseInt(t[7]), parseInt(t[8])]);
	}
	function cov_of(ctg, s, e, own_s, own_e) {
		var v = on[ctg], best = 0;
		if (s == e) {
			var n = own_s < s && s < own_e? 0 : 1;
			for (var i = 0; i < v.length; ++i)
				if (v[i][0] < s && s < v[i][1]) ++n;
			return n;
		}
		var at = [s];
		for (var i = 0; i < v.length; ++i)
			if (v[i][0] > s && v[i][0] < e) at.push(v[i][0]);
		for (var j = 0; j < at.length; ++j) {
			var n = 0;
			for (var i = 0; i < v.length; ++i)
				if (v[i][0] <= at[j] && at[j] < v[i][1]) ++n;
			if (n > best) best = n;
		}
		return best;
	}
	for (var li = 0; li < all_lines.length; ++li) {
		var line = all_lines[li];
		var m, t = line.split("\\t", 12);
		if (t.length < 12 || t[5] == '*') continue; // unmapped
		for (var i = 6; i <= 11; ++i)
			t[i] = parseInt(t[i]);
		if (t[10] < min_cov_len || t[11] < min_mapq) continue;
""")
    sub("				++out[i][3];\n", "				;\n")
    sub("out.push([t[5], x, x+1, cov,", "out.push([t[5], x, x+1, cov_of(t[5], x, x+1, t[7], t[8]),")
    sub("out.push([t[5], x, x, cov,", "out.push([t[5], x, x, cov_of(t[5], x, x, t[7], t[8]),")
    sub("out.push([t[5], x, x + l, cov,", "out.push([t[5], x, x + l, cov_of(t[5], x, x + l, t[7], t[8]),")
open(sys.argv[2], "w").write(js)
