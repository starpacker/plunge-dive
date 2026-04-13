import cv2
import numpy as np
import pandas as pd
import math
import sys
import os
from datetime import datetime

# ================= 参数配置 =================
VIDEO_PATH = 'dive_p3.mp4'
REAL_BIRD_LENGTH = 0.95  # 北方塘鹅平均体长约 90-100cm，这里取 0.95米
# ===========================================

class Logger(object):
    """
    一个简单的日志记录器，将控制台输出同时保存到文件。
    """
    def __init__(self, filename):
        self.terminal = sys.stdout
        self.log = open(filename, "w", encoding='utf-8')

    def write(self, message):
        self.terminal.write(message)
        self.log.write(message)
        self.log.flush() # 确保实时写入文件，防止崩溃丢失

    def flush(self):
        # 这个flush方法是必须的，为了兼容python的IO系统
        self.terminal.flush()
        self.log.flush()

class BirdTracker:
    def __init__(self, video_path, unique_id):
        self.cap = cv2.VideoCapture(video_path)
        if not self.cap.isOpened():
            raise ValueError("无法打开视频")
        
        self.fps = self.cap.get(cv2.CAP_PROP_FPS)
        self.total_frames = int(self.cap.get(cv2.CAP_PROP_FRAME_COUNT))
        self.width = int(self.cap.get(cv2.CAP_PROP_FRAME_WIDTH))
        self.height = int(self.cap.get(cv2.CAP_PROP_FRAME_HEIGHT))
        
        self.unique_id = unique_id # 接收唯一编号
        self.scale = None  
        self.tracks = []   
        self.current_frame_idx = 0
        
        # 鼠标交互状态
        self.drawing_line = False
        self.calib_start_pt = None
        self.calib_end_pt = None
        self.temp_img = None
        
        print(f"视频加载成功: {self.width}x{self.height} @ {self.fps} FPS")
        print(f"本次任务 ID: {self.unique_id}")

    def mouse_callback_calibration(self, event, x, y, flags, param):
        if event == cv2.EVENT_LBUTTONDOWN:
            self.drawing_line = True
            self.calib_start_pt = (x, y)
        
        elif event == cv2.EVENT_MOUSEMOVE:
            if self.drawing_line:
                img_copy = self.temp_img.copy()
                cv2.line(img_copy, self.calib_start_pt, (x, y), (0, 255, 255), 2)
                cv2.imshow("Bird Tracker", img_copy)

        elif event == cv2.EVENT_LBUTTONUP:
            self.drawing_line = False
            self.calib_end_pt = (x, y)
            
            cv2.line(self.temp_img, self.calib_start_pt, self.calib_end_pt, (0, 255, 0), 2)
            cv2.circle(self.temp_img, self.calib_start_pt, 4, (0, 0, 255), -1)
            cv2.circle(self.temp_img, self.calib_end_pt, 4, (0, 0, 255), -1)
            cv2.imshow("Bird Tracker", self.temp_img)
            
            dist_px = math.sqrt((self.calib_start_pt[0] - x)**2 + (self.calib_start_pt[1] - y)**2)
            if dist_px > 0:
                self.scale = REAL_BIRD_LENGTH / dist_px
                print(f"\n[定标完成] 线长: {dist_px:.2f} 像素")
                print(f"[比例尺] 1 像素 = {self.scale:.5f} 米")
                print(">>> 按 'Space' 键确认并开始追踪，按 'r' 键重画")
            else:
                print("距离太短，请重画。")

    def mouse_callback_tracking(self, event, x, y, flags, param):
        if event == cv2.EVENT_LBUTTONDOWN:
            self.tracks.append((self.current_frame_idx, x, y))
            print(f"帧 {self.current_frame_idx}: 记录坐标 ({x}, {y})")
            
            cv2.circle(self.temp_img, (x, y), 5, (0, 0, 255), -1)
            cv2.imshow("Bird Tracker", self.temp_img)
            self.waiting_for_click = False

    def run(self):
        cv2.namedWindow("Bird Tracker")
        
        print("\n====== 阶段 1: 比例尺定标 ======")
        print(" [A] / [D] : 上一帧 / 下一帧")
        print(" [鼠标拖拽]: 从鸟嘴画一条线到鸟尾")
        print(" [Space]   : 确认并进入追踪模式")
        
        self.cap.set(cv2.CAP_PROP_POS_FRAMES, 0)
        
        while True:
            ret, frame = self.cap.read()
            if not ret: break
            
            self.temp_img = frame.copy()
            self.current_frame_idx = int(self.cap.get(cv2.CAP_PROP_POS_FRAMES))
            
            cv2.putText(self.temp_img, f"CALIBRATION - Frame: {self.current_frame_idx}", (20, 40), 
                        cv2.FONT_HERSHEY_SIMPLEX, 1, (0, 255, 255), 2)
            
            cv2.imshow("Bird Tracker", self.temp_img)
            cv2.setMouseCallback("Bird Tracker", self.mouse_callback_calibration)
            
            key = cv2.waitKey(0)
            
            if key == ord('d'): 
                pass 
            elif key == ord('a'): 
                cur = self.cap.get(cv2.CAP_PROP_POS_FRAMES)
                self.cap.set(cv2.CAP_PROP_POS_FRAMES, max(0, cur - 2))
            elif key == ord('r'): 
                self.cap.set(cv2.CAP_PROP_POS_FRAMES, self.current_frame_idx - 1)
            elif key == 32: # Space
                if self.scale is not None:
                    break
                else:
                    print("请先在画面上画线定标！")
            elif key == ord('q'):
                return

        print("\n====== 阶段 2: 目标追踪 ======")
        print(" [鼠标点击]: 鸟的重心 -> 自动下一帧")
        print(" [S]       : 跳过当前帧")
        print(" [Q]       : 结束并保存")
        
        self.cap.set(cv2.CAP_PROP_POS_FRAMES, 0)
        cv2.setMouseCallback("Bird Tracker", self.mouse_callback_tracking)
        
        while True:
            ret, frame = self.cap.read()
            if not ret: break
            
            self.current_frame_idx = int(self.cap.get(cv2.CAP_PROP_POS_FRAMES))
            self.temp_img = frame.copy()
            
            cv2.putText(self.temp_img, f"TRACKING - Frame: {self.current_frame_idx}", (20, 40), 
                        cv2.FONT_HERSHEY_SIMPLEX, 1, (0, 255, 0), 2)
            
            cv2.imshow("Bird Tracker", self.temp_img)
            
            self.waiting_for_click = True
            
            while self.waiting_for_click:
                key = cv2.waitKey(1) & 0xFF
                if key == ord('q'):
                    self.calculate_results()
                    return
                elif key == ord('s'):
                    print(f"跳过帧 {self.current_frame_idx}")
                    self.waiting_for_click = False

        self.calculate_results()

    def calculate_results(self):
        self.cap.release()
        cv2.destroyAllWindows()
        
        if len(self.tracks) < 2:
            print("数据点太少，无法计算。")
            return

        print("\n正在计算速度...")
        df = pd.DataFrame(self.tracks, columns=['Frame', 'X', 'Y'])
        
        # 计算
        df['dt'] = (df['Frame'].diff()) / self.fps
        df['dx_px'] = df['X'].diff()
        df['dy_px'] = df['Y'].diff()
        df['dist_px'] = np.sqrt(df['dx_px']**2 + df['dy_px']**2)
        
        df['dist_m'] = df['dist_px'] * self.scale
        df['speed_mps'] = df.apply(lambda row: row['dist_m'] / row['dt'] if row['dt'] > 0 else 0, axis=1)
        df['speed_smooth'] = df['speed_mps'].rolling(window=3).mean()
        
        # 使用 unique_id 生成文件名
        csv_filename = f'bird_speed_{self.unique_id}.csv'
        
        df.to_csv(csv_filename, index=False)
        
        print("\n================ 最终结果 ================")
        print(f"结果文件: {csv_filename}")
        print(f"比例尺: 1 px = {self.scale:.5f} m")
        print(f"最大瞬时速度: {df['speed_smooth'].max():.2f} m/s")
        print(f"最终记录速度: {df['speed_smooth'].iloc[-1]:.2f} m/s")
        print("==========================================")

if __name__ == "__main__":
    # 1. 生成唯一时间戳 ID (格式: YYYYMMDD_HHMMSS)
    unique_id = datetime.now().strftime("%Y%m%d_%H%M%S")
    
    # 2. 定义 log 文件名
    log_filename = f"run_log_{unique_id}.txt"
    
    # 3. 启动日志记录器 (开始劫持 print)
    # 之后所有的 print 都会自动写入 log_filename
    sys.stdout = Logger(log_filename)
    
    print(f"程序启动时间: {datetime.now()}")
    print(f"日志文件将保存为: {log_filename}")
    
    # 4. 运行主程序
    try:
        tracker = BirdTracker(VIDEO_PATH, unique_id)
        tracker.run()
    except Exception as e:
        print(f"发生错误: {e}")
    finally:
        print(f"程序结束时间: {datetime.now()}")