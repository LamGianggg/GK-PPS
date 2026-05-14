if (!require("png")) install.packages("png")
if (!require("jpeg")) install.packages("jpeg")
library(png)
library(jpeg)

# -------------------- HÀM LAGRANGE CƠ BẢN --------------------
LargCoef <- function(xi, x, j) {
  N <- length(xi)
  Lj <- 1
  for (k in 1:N) {
      if (j != k) {
        Lj <- Lj * (x - xi[k]) / (xi[j] - xi[k])
      }
  }
  return(Lj)
}

LargInter <- function(xi, yi, x) {
  N <- length(xi)
  P <- 0
  for (j in 1:N){ 
    P <- P + LargCoef(xi, x, j) * yi[j]
  }
  return(P)
}

# -------------------- HÀM HERMITE CƠ BẢN (SLIDE) --------------------
DiffLj <- function(xi, x, j) {
  dx <- 1e-6
  Ljp <- LargCoef(xi, x + dx, j)
  Ljm <- LargCoef(xi, x - dx, j)
  return((Ljp - Ljm) / (2 * dx))
}

HermiteInterp <- function(xi, Fi, dFi, x) {
  N <- length(xi)
  P <- 0
  for (j in 1:N) {
    Lj <- LargCoef(xi, x, j)
    dLj <- DiffLj(xi, x, j)
    Hj <- (1 - 2 * (x - xi[j]) * dLj) * Lj^2
    Hbarj <- (x - xi[j]) * Lj^2
    P <- P + Hj * Fi[j] + Hbarj * dFi[j]
  }
  return(P)
}

# -------------------- HÀM ĐỌC ẢNH --------------------
read_image_rgb <- function(file_path) {
  ext <- tolower(tools::file_ext(file_path))
  img <- if (ext == "png") readPNG(file_path) else if (ext %in% c("jpg", "jpeg")) readJPEG(file_path) else stop("Chỉ hỗ trợ PNG/JPG")
  
  if (dim(img)[3] == 4){ 
    img <- img[,,1:3]
  }
  
  if (length(dim(img)) == 2){ 
    img <- array(img, dim = c(nrow(img), ncol(img), 3))
  }
  return(img)
}

#------Lagrange------

lagrange_1d <- function(x_old, y_old, x_new) {
  n <- length(x_old)
  y_new <- numeric(length(x_new))
  
  for (i in seq_along(x_new)) {
    x <- x_new[i]
    if (x <= x_old[1]) {
      y_new[i] <- y_old[1]
    } else if (x >= x_old[n]) {
      y_new[i] <- y_old[n]
    } else {
      idx <- findInterval(x, x_old)
      xi_local <- x_old[c(idx, idx+1)]
      yi_local <- y_old[c(idx, idx+1)]
      y_new[i] <- LargInter(xi_local, yi_local, x)
    }
  }
  
  return(y_new)
}

scale_channel_lagrange <- function(ch, scale_factor) {
  old_hang <- nrow(ch) 
  old_cot <- ncol(ch)
  
  new_hang <- round(old_hang * scale_factor) 
  new_cot <- round(old_cot * scale_factor)
  
  x_old <- 1:old_cot
  y_old <- 1:old_hang
  
  x_new <- seq(1, old_cot, length.out = new_cot)
  y_new <- seq(1, old_hang, length.out = new_hang)
  
  temp <- matrix(0, old_hang, new_cot)
  
  for (i in 1:old_hang) {
    temp[i,] <- lagrange_1d(x_old, ch[i,], x_new)
  }
  
  ch_new <- matrix(0, new_hang, new_cot)
  for (j in 1:new_cot) {
    ch_new[,j] <- lagrange_1d(y_old, temp[,j], y_new)
  }
  
  ch_new <- pmax(0, pmin(1, ch_new))
  return(ch_new)
}

# ==================== HERMITE TOÀN CỤC (THEO SLIDE, CHẬM) ====================
# Hàm tính đạo hàm xấp xỉ cho toàn bộ vector (dùng sai phân)
approx_derivative <- function(y) {
  n <- length(y)
  dy <- numeric(n)
  
  if (n == 1){ 
    return(0)
  }
  
  dy[1] <- (y[2] - y[1])
  dy[n] <- (y[n] - y[n-1])
  
  if (n > 2) {
    for (i in 2:(n-1)) {
      dy[i] <- (y[i+1] - y[i-1]) / 2
    }
  }  
  
  return(dy)
}

hermite_1d <- function(x_old, y_old, x_new) {
  dy_old <- approx_derivative(y_old)
  y_new <- numeric(length(x_new))
  
  for (i in seq_along(x_new)) {
    x <- x_new[i]
    if (x <= x_old[1]) {
      y_new[i] <- y_old[1]
    } else if (x >= x_old[length(x_old)]) {
      y_new[i] <- y_old[length(y_old)]
    } else {
      y_new[i] <- HermiteInterp(x_old, y_old, dy_old, x)
    }
  }
  return(y_new)
}

scale_channel_hermite <- function(ch, scale_factor) {
  old_hang <- nrow(ch) 
  old_cot <- ncol(ch)
  
  new_hang <- round(old_hang * scale_factor)
  new_cot <- round(old_cot * scale_factor)
  
  x_new <- seq(1, old_cot, length.out = new_cot)
  y_new <- seq(1, old_hang, length.out = new_hang)
  
  # Nội suy hàng
  temp <- matrix(0, old_hang, new_cot)
  for (i in 1:old_hang) {
    temp[i,] <- hermite_1d(1:old_cot, ch[i,], x_new)
  }
  
  # Nội suy cột
  ch_new <- matrix(0, new_hang, new_cot)
  for (j in 1:new_cot) {
    ch_new[,j] <- hermite_1d(1:old_hang, temp[,j], y_new)
  }
  
  ch_new <- pmax(0, pmin(1, ch_new))
  
  return(ch_new)
}

# ==================== HERMITE CỤC BỘ (CUBIC HERMITE, NHANH) ====================

hermite_cubic_segment <- function(x0, x1, y0, y1, dy0, dy1, x) {
  t <- (x - x0) / (x1 - x0)
  H00 <- 2*t^3 - 3*t^2 + 1
  H10 <- t^3 - 2*t^2 + t
  H01 <- -2*t^3 + 3*t^2
  H11 <- t^3 - t^2
  return(H00*y0 + H10*dy0*(x1-x0) + H01*y1 + H11*dy1*(x1-x0))
}

hermite_piecewise_1d <- function(x_old, y_old, x_new) {
  n <- length(x_old)
  dy_old <- approx_derivative(y_old)
  y_new <- numeric(length(x_new))
  
  for (i in seq_along(x_new)) {
    x <- x_new[i]
    if (x <= x_old[1]) {
      y_new[i] <- y_old[1]
    } else if (x >= x_old[n]) {
      y_new[i] <- y_old[n]
    } else {
      idx <- findInterval(x, x_old)
      
      x1 <- x_old[idx] 
      x2 <- x_old[idx+1]
      
      y1 <- y_old[idx] 
      y2 <- y_old[idx+1]
      
      dy1 <- dy_old[idx] 
      dy2 <- dy_old[idx+1]
      
      y_new[i] <- hermite_cubic_segment(x1, x2, y1, y2, dy1, dy2, x)
    }
  }
  return(y_new)
}

scale_channel_hermite_piecewise <- function(ch, scale_factor) {
  old_hang <- nrow(ch) 
  old_cot <- ncol(ch)
  
  new_hang <- round(old_hang * scale_factor) 
  new_cot <- round(old_cot * scale_factor)
  
  x_old <- 1:old_cot 
  y_old <- 1:old_hang
  
  x_new <- seq(1, old_cot, length.out = new_cot)
  y_new <- seq(1, old_hang, length.out = new_hang)
  
  temp <- matrix(0, old_hang, new_cot)
  for (i in 1:old_hang) {
    temp[i,] <- hermite_piecewise_1d(x_old, ch[i,], x_new)
  }
  
  ch_new <- matrix(0, new_hang, new_cot)
  for (j in 1:new_cot) {
    ch_new[,j] <- hermite_piecewise_1d(y_old, temp[,j], y_new)
  }
  
  ch_new <- pmax(0, pmin(1, ch_new))
  return(ch_new)
}

# ==================== THỰC THI VỚI ẢNH THẬT ====================
scale_factor <- 2
file_path <- "D:/UserData/Documents/VJU.png"   # THAY ĐƯỜNG DẪN
file_lagrange <- "D:/UserData/Documents/ket_qua_lagrange.png"   # THAY ĐƯỜNG DẪN
file_hermite <- "D:/UserData/Documents/ket_qua_hermite_piece.png"   # THAY ĐƯỜNG DẪN
img_original <- read_image_rgb(file_path)
img_lagrange <- read_image_rgb(file_lagrange)
img_hermite<- read_image_rgb(file_hermite)
cat("Ảnh gốc:", dim(img_original), "\n")
cat("Ảnh lagrange:", dim(img_lagrange), "\n")
cat("Ảnh hermite:", dim(img_hermite), "\n")

# Lagrange
t1 <- system.time({
  img_lagrange <- array(0, dim = c(round(nrow(img_original)*scale_factor), round(ncol(img_original)*scale_factor), 3))
  for (c in 1:3) {
    img_lagrange[,,c] <- scale_channel_lagrange(img_original[,,c], scale_factor)
  }
})
cat("Lagrange thời gian:", t1["elapsed"], "giây\n")

# Hermite cục bộ
t2 <- system.time({
  img_hermite_piece <- array(0, dim = dim(img_lagrange))
  for (c in 1:3) {
    img_hermite_piece[,,c] <- scale_channel_hermite_piecewise(img_original[,,c], scale_factor)
  }
})
cat("Hermite thời gian:", t2["elapsed"], "giây\n")

# Hermite toàn cục
chạy_toan_cuc <- FALSE  # đặt thành TRUE nếu bạn muốn thử (sẽ rất chậm)
if (chạy_toan_cuc) {
  t3 <- system.time({
    img_hermite_global <- array(0, dim = dim(img_lagrange))
    for (c in 1:3) {
      img_hermite_global[,,c] <- scale_channel_hermite(img_original[,,c], scale_factor)
    }
  })
  cat("Hermite toàn cục (theo slide) thời gian:", t3["elapsed"], "giây\n")
  png::writePNG(img_hermite_global, "ket_qua_hermite_global.png")
}

# Lưu kết quả
png::writePNG(img_original, "anh_goc.png")
png::writePNG(img_lagrange, "ket_qua_lagrange.png")
png::writePNG(img_hermite_piece, "ket_qua_hermite_piece.png")
cat("✅ Đã lưu ảnh gốc, Lagrange, Hermite piecewise.\n")

