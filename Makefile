# 与 build.sh 等价的 Makefile。
# build.sh 是"一把梭"脚本，这个文件把它拆成可按需触发的目标，改一处只重跑受影响的部分。
#
#   make            等价于 ./build.sh（算能带、重连、拟合、核矩阵、全部作图）
#   make bands      只算 7 组能带
#   make reconnect  只跑 strap 的最小曲率拼接
#   make fitting    只跑残差诊断与两套拟合
#   make kernel     只跑式 (6) 的核矩阵
#   make plots      只作图
#   make clean      删 bin/ 与 data/、img/ 下的产物

CC      ?= clang
CFLAGS  ?= -Wall -Wextra -std=c99 -O2
CPPFLAGS = -I. -Iinclude
LDLIBS   = -lm

LIBSRC = include/mat.c include/tb.c include/herm3.c include/kpath.c \
         include/gwdata.c include/strap.c
SRC    = src/main.c $(LIBSRC)

BIN  = bin
DATA = data

# 终端：优先 pngcairo，没有就退回 png；完全没装 gnuplot 时图全部跳过
GP_TERMS := $(shell gnuplot -e 'set print "-"; print GPVAL_TERMINALS' 2>/dev/null)
	ifeq ($(findstring pngcairo,$(GP_TERMS)),pngcairo)
GTERM := pngcairo
	else ifneq ($(GP_TERMS),)
GTERM := png
	endif
HAVE_GP := $(shell command -v gnuplot >/dev/null 2>&1 && echo 1)

PLOT = gnuplot -e "GTERM='$(GTERM)'"

.PHONY: all bands reconnect fitting kernel plots clean check-gp
all: bands reconnect fitting kernel plots

# ---------------------------------------------------------------- 能带
# 每个目标对应 build.sh 里的一个 build_run 调用，宏不同而已
$(BIN)/main_nn: src/main.c $(LIBSRC) | $(BIN)
	$(CC) $(CFLAGS) $(CPPFLAGS) -DNNN_MODEL=0 -DSOC_MODEL=0 -DSOC_SPIN=0 -o $@ $^ $(LDLIBS)
$(BIN)/main_tnn: src/main.c $(LIBSRC) | $(BIN)
	$(CC) $(CFLAGS) $(CPPFLAGS) -DNNN_MODEL=1 -DSOC_MODEL=0 -DSOC_SPIN=0 -o $@ $^ $(LDLIBS)
$(BIN)/main_soc: src/main.c $(LIBSRC) | $(BIN)
	$(CC) $(CFLAGS) $(CPPFLAGS) -DNNN_MODEL=1 -DSOC_MODEL=1 -DSOC_SPIN=0 -o $@ $^ $(LDLIBS)
$(BIN)/main_soc_spin: src/main.c $(LIBSRC) | $(BIN)
	$(CC) $(CFLAGS) $(CPPFLAGS) -DNNN_MODEL=1 -DSOC_MODEL=1 -DSOC_SPIN=1 -o $@ $^ $(LDLIBS)
$(BIN)/main_nn_gw_path: src/main.c $(LIBSRC) | $(BIN)
	$(CC) $(CFLAGS) $(CPPFLAGS) -DNNN_MODEL=0 -DPATH_MODE=1 -o $@ $^ $(LDLIBS)
$(BIN)/main_tnn_gw_path: src/main.c $(LIBSRC) | $(BIN)
	$(CC) $(CFLAGS) $(CPPFLAGS) -DNNN_MODEL=1 -DPATH_MODE=1 -o $@ $^ $(LDLIBS)
$(BIN)/main_tnn_gw_fit: src/main.c $(LIBSRC) | $(BIN)
	$(CC) $(CFLAGS) $(CPPFLAGS) -DNNN_MODEL=1 -DPARAM_SET=2 -DPATH_MODE=1 -o $@ $^ $(LDLIBS)

$(DATA)/band_%.dat: $(BIN)/main_%
	$< > $@

bands: $(DATA)/band_nn.dat $(DATA)/band_tnn.dat $(DATA)/band_soc.dat \
       $(DATA)/band_soc_spin.dat $(DATA)/band_nn_gw_path.dat \
       $(DATA)/band_tnn_gw_path.dat $(DATA)/band_tnn_gw_fit.dat

# ---------------------------------------------------------------- 拼接
$(BIN)/main_reconnect_pbe: tools/main_reconnect_pbe.c $(LIBSRC) | $(BIN)
	$(CC) $(CFLAGS) $(CPPFLAGS) -o $@ $^ $(LDLIBS)

MoS2-pbe-reconnected.txt: $(BIN)/main_reconnect_pbe MoS2-pbe.txt
	$(BIN)/main_reconnect_pbe MoS2-pbe.txt $@
MoS2-pbe-ncl-reconnected.txt: $(BIN)/main_reconnect_pbe MoS2-pbe-ncl.txt
	$(BIN)/main_reconnect_pbe MoS2-pbe-ncl.txt $@

reconnect: MoS2-pbe-reconnected.txt MoS2-pbe-ncl-reconnected.txt

# ---------------------------------------------------------------- 拟合
$(BIN)/main_residual: src/main_residual.c $(LIBSRC) | $(BIN)
	$(CC) $(CFLAGS) $(CPPFLAGS) -o $@ $^ $(LDLIBS)
$(BIN)/main_fitting: src/main_fitting.c $(LIBSRC) | $(BIN)
	$(CC) $(CFLAGS) $(CPPFLAGS) -DNNN_MODEL=1 -o $@ $^ $(LDLIBS)
	# 对照组：不拼接、按排序块配对（CB_PICK 0,1），输出前缀换成 data/unconnected_
$(BIN)/main_fitting_unconnected: src/main_fitting.c $(LIBSRC) | $(BIN)
	$(CC) $(CFLAGS) $(CPPFLAGS) -DNNN_MODEL=1 -DRECONNECT=0 -DCB_PICK_A=0 \
	-DCB_PICK_B=1 -DOUT_PREFIX='"data/unconnected_"' -o $@ $^ $(LDLIBS)

$(DATA)/report_residual.txt: $(BIN)/main_residual $(DATA)/band_tnn_gw_path.dat
	$< > $@
$(DATA)/report_fitting.txt: $(BIN)/main_fitting
	$< > $@
$(DATA)/report_fitting_unconnected.txt: $(BIN)/main_fitting_unconnected
	$< > $@

fitting: $(DATA)/report_residual.txt $(DATA)/report_fitting.txt \
         $(DATA)/report_fitting_unconnected.txt

# 文档插图要的并排表：两个拟合结果按行拼在一起
$(DATA)/fig_stitch.dat: $(DATA)/gw_bands.dat $(DATA)/unconnected_gw_bands.dat doc/fig/pair.awk
	awk -f doc/fig/pair.awk $< $(word 2,$^) > $@

# ---------------------------------------------------------------- 式 (6)
$(BIN)/main_bse_kernel: src/main_bse_kernel.c $(LIBSRC) | $(BIN)
	$(CC) $(CFLAGS) $(CPPFLAGS) -o $@ $^ $(LDLIBS)

$(DATA)/report_bse_kernel.txt: $(BIN)/main_bse_kernel
	$(BIN)/main_bse_kernel 16 > $@

kernel: $(DATA)/report_bse_kernel.txt

# ---------------------------------------------------------------- 作图
# 每组图依赖它读的数据；gnuplot 脚本没变、数据没变就不重画
IMG_TB   = $(addprefix img/TB/,$(addsuffix .png,NN NN-NNN-TNN NN-NNN-TNN-SOC NN-NNN-TNN-SOC-SPIN))
IMG_TBR  = $(addprefix img/TB-reconnected/,$(addsuffix .png,NN NN-NNN-TNN NN-NNN-TNN-SOC NN-NNN-TNN-SOC-SPIN))
IMG_GW   = $(addprefix img/GW/,$(addsuffix .png,gw_vs_pbe residual fit_result reconnect result))
IMG_DOC  = $(addprefix doc/fig/,$(addsuffix .png,fig_stitch fig_fit fig_keldysh))

img/TB/%.png: gnuplot/TB/plot_%.gp
	@mkdir -p $(@D)
	@test -n "$(GTERM)" || { echo "[WARN] 没有 gnuplot，跳过 $@"; exit 0; }
	$(PLOT) $<
img/TB-reconnected/%.png: gnuplot/TB-reconnected/plot_%.gp
	@mkdir -p $(@D)
	@test -n "$(GTERM)" || { echo "[WARN] 没有 gnuplot，跳过 $@"; exit 0; }
	$(PLOT) $<
img/GW/%.png: gnuplot/GW/plot_%.gp $(DATA)/band_tnn_gw_path.dat
	@mkdir -p $(@D)
	@test -n "$(GTERM)" || { echo "[WARN] 没有 gnuplot，跳过 $@"; exit 0; }
	$(PLOT) $<
doc/fig/%.png: doc/fig/%.gp
	@mkdir -p $(@D)
	@test -n "$(GTERM)" || { echo "[WARN] 没有 gnuplot，跳过 $@"; exit 0; }
	$(PLOT) $<

plots: $(IMG_TB) $(IMG_TBR) $(IMG_GW) $(IMG_DOC) $(DATA)/fig_stitch.dat

$(BIN):
	@mkdir -p $@

clean:
	rm -rf $(BIN)
	rm -f $(DATA)/band_*.dat $(DATA)/report_*.txt $(DATA)/fig_stitch.dat \
	$(DATA)/bse_kernel.dat MoS2-pbe-reconnected.txt MoS2-pbe-ncl-reconnected.txt
	rm -f $(IMG_TB) $(IMG_TBR) $(IMG_GW) $(IMG_DOC)
