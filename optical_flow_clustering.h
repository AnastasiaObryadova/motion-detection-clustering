#ifndef OPTICAL_FLOW_CLUSTERING_H
#define OPTICAL_FLOW_CLUSTERING_H

#ifdef __cplusplus
extern "C" {
#endif

// Структура FrameObjectsData объявлена во внешнем модуле (не входит в репозиторий)
typedef struct FrameObjectsData FrameObjectsData;

#define FRAME_WIDTH 640  // макс. ширина выводимого кадра
#define FRAME_HEIGHT 480 // макс. высота выводимого кадра

/**
 *  @brief Определение направления движения ключевой точки по скорости.
 *  
 */
void MarkingDirectionMovementKeyPoints(float Vx, float Vy, int idxKP, char* KPmark, int* right, int* left, int* up, int* down);

typedef struct {
    int frame_height; 
    int frame_width;
    char* frame;//текущий кадр
    int *resize_keypoints1; // массив координат ключевых точек {x1, y1, x2, y2...}
    float min_gradient_magnitude; //==0 - нет фильтрации. Если точка не проходит фильтр ее скорость = 0
    char* KPmark; // массив меток направления для каждой точки
    char* Vx_data;
    char* Vy_data;
    int KPnum1; //количество ключевых точек в resize_keypoints1
    int max_data_size;
    char* frame1; //предыдущий кадр
    int block_size; //размер окна нечетный
} OpticalFlowCalculationParam;
/**
 *  @brief Вычисление оптического потока методом Лукаса-Канаде. Вычисляет градиенты в окне около ключевой точки. Быстрее, если мало точек и небольшое окно.
 *  
 *  
 */
void Optical_Flow_Calculation_BlocksGrd(OpticalFlowCalculationParam* param, int* right, int* left, int* up, int* down);

/**
 *  @brief Функция вычисления оптического потока методом Лукаса-Канаде. Вычисляет градиенты по всему кадру сразу. Быстрее, если много точек и большое окно.
 *  
 *  @param Ix malloc(max_data_size * sizeof(float)) хранит градиенты для всего кадра
 *  @param Iy malloc(max_data_size * sizeof(float)) хранит градиенты для всего кадра
 *  @param It malloc(max_data_size * sizeof(float)) хранит градиенты для всего кадра
 */
void Optical_Flow_Calculation_FullGrd(OpticalFlowCalculationParam* param, float* Ix, float* Iy, float* It, int* right, int* left, int* up, int* down);

typedef struct {
    int k; //количество кластеров на которое разбиваются данные (k <= points_num)
    int* keypoints_mark; //массив координат точек {x1, y1, x2, y2...} 
    int points_num; //количество точек
    float eps; //порог смещения центров кластеров для остановки алгоритма
    char* cluster_mark;////массив меток (0, 1, 2...) - номер кластера к которому принадлежит точка
    int indexI; //индекс в массиве keypoints_mark, указывающий на начало точек текущего направления
    int borders; //если == 1 отображаются рамки BoundingBox для каждого кластера, иначе вычисляется коэффициент силуэта
    float* s; //массив значений коэффициентов силуэта. Значение записывается в s[k]
    int minb; //минимальное расстояние между кластерами
    int maxa; //максимальное расстояние между точками кластера. При выходе за ограничения данное количество кластеров считается неподходящим 
} KmeansParam;

/**
 *  @brief Кластеризация ключевых точек методом K-means++ с вычислением коэффициента силуэта.
 *  
 *  @param out Структура для сохранения координат рамок
 *  @param Wb Вес расстояния между кластерами (при Wb == 1 не используется)
 */
void KmeansS(KmeansParam* params, FrameObjectsData* out, float Wb);

typedef struct {
    int points_num; //количество точек
    FrameObjectsData *out; //структура для вывода рамок кластеров
    int minK; //минимальное количество кластеров > 0
    int maxK; //максимальное количество кластеров
    char* KPmark; //массив меток (0, 1, 2...)направления движения точек {m1, m2, m3...}. если метка = 0 точка неподвижна (не кластеризуется)
    int* keypoints; //массив координат точек {x1, y1, x2, y2...} 
    int maxI; //количество направлений движения (не считая = 0)
    float eps; //порог смещения центров кластеров
    int minb; //минимальное расстояние между кластерами
    int maxa; //максимальное расстояние между точками кластера. При выходе за ограничения данное количество кластеров считается неподходящим 
    char* cluster_mark; // [FRAME_WIDTH * FRAME_HEIGHT * sizeof(char)]
    float silhouette_coeff_one_cluster;//значение от -1 до 1, оценивающее качество кластеризации при одном кластере 
} SilhouetteParam;

/**
 * @brief Оценка качества кластеризации для выбора оптимального количества кластеров методом силуэта.
 * @details Циклически вызывает KmeansS.
 *  
 */
void Silhouette(SilhouetteParam* par);

#ifdef __cplusplus
}
#endif

#endif
