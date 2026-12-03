#ifndef FRAME_DIFF_CLUSTERING_H
#define FRAME_DIFF_CLUSTERING_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {

    int w;
    int h;
    int x;
    int y;
    unsigned int color;
}border;

typedef struct {
    border *border;
    char* frame_out;
    
    int frame_width;
    int frame_height;
    int border_count;
    
}FrameObjectsData;

typedef struct { 
    int* keypoints_mark; //массив координат точек {x1, y1, x2, y2...} 
    char* cluster_mark;//массив меток (0, 1, 2...) - номер кластера к которому принадлежит точка
    int k; //количество кластеров на которое разбиваются данные
    int points_num; //количество точек
    float eps; //расстояние между старым и новым центром кластера, до его достижения продолжается уточнение расположения кластеров
} KmeansParam;

/**
 *  @brief Функция кластеризации
 *  
 *  @param out для вывода границ на экран
 */
void Kmeans(KmeansParam* params, FrameObjectsData* out);

/**
 * @brief Отрисовывает прямоугольные рамки на черно-белом кадре.
 * 
 * Функция принимает структуру данных процессора видео и заполняет пиксели
 * по контуру найденных рамок максимальной яркостью (255).
 * 
 * @param out_data Указатель на структуру с метаданными рамок (FrameObjectsData)
 * @param frame    Указатель на линейный буфер кадра (1 байт на пиксель)
 */
void drawBordersGrayscale(FrameObjectsData *out_data, char *frame);

/**
 *  @brief Вычитание кадров
 *  @details 
 *  
 *  @param noise_threshold от 0 до 255. значения разности, равные и меньше порога, считаются за шум
 *  
 */
int frameSubtraction(char *prev_frame, char *current_frame, char *result_frame, int frame_size, unsigned char noise_threshold, KmeansParam *kmeans_param);

#endif
#endif

