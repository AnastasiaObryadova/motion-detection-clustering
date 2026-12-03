#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "frame_diff_clustering.h"

#define FRAME_WIDTH 640  //макс. ширина выводимого кадра
#define FRAME_HEIGHT 480 //макс. высота выводимого кадра

int frameSubtraction(char *prev_frame, char *current_frame, char *result_frame, int frame_size, unsigned char noise_threshold, KmeansParam *kmeans_param){
    int n = 0;
    for (int i = 0; i < frame_size; i++) {
        
        int diff = abs(prev_frame[i] - current_frame[i]);
        
        if(diff > noise_threshold){
            result_frame[i] = 255;
            n++;
        }
        else{
            result_frame[i] = 0;
        }
    }
    if(n == 0){
        return 2;
    }
    int *keypoints = malloc(sizeof(int) * 2 * n);
    if (keypoints == NULL) {
        printf("Ошибка выделения памяти для keypoints\n");
        return 1;
    }
    
    int m = 0; 
    int x = 0;
    int y = 0;
    for (int i = 0; i < frame_size; i++) {
        
        if (result_frame[i] == 255){
            if (m >= 2 * n) {
                printf("Предупреждение: Индекс m (%d) превысил размер массива (%d)!\n", m, 2*n);
                break; 
            }
            keypoints[m] = x;
            m++;
            keypoints[m] = y;
            m++;
        }
          
        // обновление координат без деления:
        x++;
        if (x >= FRAME_WIDTH) {
            x = 0;
            y++;
        }
        
    } 
    
    kmeans_param->keypoints_mark = keypoints;
    kmeans_param->points_num = n;
    return 0;
}

void Kmeans(KmeansParam* params, FrameObjectsData* out){
    int indexI = 0;
    int k = params->k;
    int* keypoints_mark = params->keypoints_mark;
    int n = params->points_num;
    float eps = params->eps;

    char* cluster_mark = params->cluster_mark;
    memset(cluster_mark, 0, FRAME_WIDTH * FRAME_HEIGHT * sizeof(char));
    int sumX[k];
    int sumY[k];
    int ClusterCenters[k * 2];//координаты центров кластеров
    int ClusterCenters0[k * 2];//предыдущие координаты центров кластеров
    int nKP[k];//счетчик количества точек в кластере
    memset(ClusterCenters, 0, k * 2 * sizeof(int));
    memset(ClusterCenters0, 0, k * 2 * sizeof(int));

    for(int ik = 0; ik < k; ik++){// Генерация случайных начальных центров кластеров 
        
        int is_unique = 0;
        int rand_num = 0;
        // Цикл работает, пока не найдет точку с уникальными координатами
        while(!is_unique) {
            rand_num = (rand() % n) * 2;
            int target_x = keypoints_mark[indexI + rand_num];
            int target_y = keypoints_mark[indexI + rand_num + 1];
            is_unique = 1; 
            // Проверка среди уже созданных центров
            for(int prev_ik = 0; prev_ik < ik; prev_ik++) {
                if(ClusterCenters[prev_ik * 2] == target_x && ClusterCenters[prev_ik * 2 + 1] == target_y) {
                    is_unique = 0; // Совпадение, нужно выбрать другую точку
                    break;
                }
            }
        }

        ClusterCenters[ik * 2 + 1] = keypoints_mark[indexI + rand_num + 1];
        ClusterCenters[ik * 2] = keypoints_mark[indexI + rand_num];
    }

    memset(sumX, 0, sizeof(sumX));
    memset(sumY, 0, sizeof(sumY));
    memset(nKP, 0, sizeof(nKP));
    int maxClusterCenterMove = 1000;
    while(maxClusterCenterMove > eps){
        for(int ik = 0; ik < k; ik++){
            ClusterCenters0[ik * 2 + 1] = ClusterCenters[ik * 2 + 1];
            ClusterCenters0[ik * 2] = ClusterCenters[ik * 2];
        }
        memset(sumX, 0, sizeof(sumX));
        memset(sumY, 0, sizeof(sumY));
        memset(nKP, 0, sizeof(nKP));
        for(int j = 0; j < n; j++){//проход по ключевым точкам
            int minD = 1000000;//минимальное расстояние от ключевой точки до центра кластера
            int bestCluster = -1;
            for(int ik = 0; ik < k; ik++){//проход по кластерам
                int d = ((ClusterCenters[2 * ik] - keypoints_mark[indexI + j * 2]) * (ClusterCenters[2 * ik] - 
                keypoints_mark[indexI + j * 2]) + ((ClusterCenters[2 * ik + 1] - 
                keypoints_mark[indexI + j * 2 + 1]) * (ClusterCenters[2 * ik + 1] - keypoints_mark[indexI + j * 2 + 1])));
                
                if(minD > d){
                    minD = d;
                    bestCluster = ik;
                }
            }
            if(bestCluster == -1) printf("ERR bestCluster == -1");//на первом кадре тк. KPnum1 =0 для предыдущего кадра
            else{
                cluster_mark[j] = bestCluster + 1;//нумерует все точки кластерами 1, 2, 3, 4 ... k
                sumX[bestCluster] += keypoints_mark[indexI + j * 2];//сумма координат по х всех точек кластера 
                sumY[bestCluster] += keypoints_mark[indexI + j * 2 + 1];
                nKP[bestCluster]++;
            }
                
            
        }
        
        for(int ik = 0 ; ik < k; ik++){//проход по кластерам для изменения центра 
            
            if (nKP[ik] > 0) {
                // Если точки есть — считаем честный виртуальный центр
                ClusterCenters[2 * ik] = (sumX[ik] / nKP[ik]);
                ClusterCenters[2 * ik + 1] = (sumY[ik] / nKP[ik]);
            } 
            else {
                // Пустой кластер
                int is_unique = 0;
                int rand_num = 0;
                int target_x = 0;
                int target_y = 0;
                int attempts = 0; // Защита от бесконечного цикла

                while(!is_unique && attempts < n) {
                    rand_num = (rand() % n) * 2;
                    target_x = keypoints_mark[indexI + rand_num];
                    target_y = keypoints_mark[indexI + rand_num + 1];
                    is_unique = 1; // Точка уникальна
                    
                    // Проверка совпадения со всеми остальными центрами (и новыми, и старыми на этом шаге)
                    for(int other_ik = 0; other_ik < k; other_ik++) {
                        if (other_ik == ik) continue; 
                        
                        if (ClusterCenters[other_ik * 2] == target_x && ClusterCenters[other_ik * 2 + 1] == target_y) {
                            is_unique = 0; // Искать другую точку
                            break;
                        }
                    }
                    attempts++;
                }
                if(attempts == n){
                    printf("attempts == n \n");
                }

                // найденные уникальные координаты
                ClusterCenters[2 * ik] = target_x;
                ClusterCenters[2 * ik + 1] = target_y;
            }
            
        }
        //условие выхода
        maxClusterCenterMove =  ((ClusterCenters[0] - ClusterCenters0[0]) * (ClusterCenters[0] - ClusterCenters0[0]) +
        (ClusterCenters[1] - ClusterCenters0[1]) * (ClusterCenters[1] - ClusterCenters0[1]));

        for(int ik = 1; ik < k; ik++){
            if ((maxClusterCenterMove < ((ClusterCenters[ik * 2]-ClusterCenters0[ik * 2]) * (ClusterCenters[ik * 2]-ClusterCenters0[ik * 2]) +
            (ClusterCenters[ik * 2 + 1]-ClusterCenters0[ik * 2 + 1]) * (ClusterCenters[ik * 2 + 1]-ClusterCenters0[ik * 2 + 1]))) ){

                maxClusterCenterMove = ((ClusterCenters[ik * 2]-ClusterCenters0[ik * 2]) * (ClusterCenters[ik * 2]-ClusterCenters0[ik * 2]) +
                (ClusterCenters[ik * 2 + 1]-ClusterCenters0[ik * 2 + 1]) * (ClusterCenters[ik * 2 + 1]-ClusterCenters0[ik * 2 + 1]));
            }
        }
    }

    int count[k];
    memset(count, 0, sizeof(int) * k);

    //координаты точек отсортированные по кластерам    
    int* cluster_points = (int*)malloc(sizeof(int) * k * 2 * n);
    if (cluster_points == NULL) {
        printf("Ошибка malloc для cluster_points\n");
        return;
    }
    memset(cluster_points, 0, sizeof(int) * k * 2 * n);

    for(int ik = 0 ; ik < k; ik++){//проход по кластерам
        for(int j = 0; j < n; j++){//проход по ключевым точкам
        
            
            if(cluster_mark[j]-1 == ik){
                cluster_points[(count[ik] + ik * n) * 2 ] = keypoints_mark[indexI + j * 2];//x
                cluster_points[(count[ik] + ik * n) * 2 + 1] = keypoints_mark[indexI + j * 2 + 1];//y
                count[ik]++;
            }
        }
    }

    int LT_ClusterCorners[k * 2];//левые верхние углы всех кластеров
    int RB_ClusterCorners[k * 2];
    memset(LT_ClusterCorners, 0, k * 2 * sizeof(int));
    memset(RB_ClusterCorners, 0, k * 2 * sizeof(int));
    for(int l = 0; l < k * 2; l++) {
        RB_ClusterCorners[l] = 0;  
        LT_ClusterCorners[l] = 640;  
    }
    //рамки
    for(int ik = 0; ik < k; ik++){
        for(int j = 0; j < nKP[ik]; j++){//проход по ключевым точкам
            
            if (cluster_points[(j + ik * n) * 2] < LT_ClusterCorners[ik * 2])
            LT_ClusterCorners[ik * 2] = cluster_points[(j + ik * n) * 2];//x
            if (cluster_points[(j + ik * n) * 2 + 1]  < LT_ClusterCorners[ik * 2 + 1]) 
            LT_ClusterCorners[ik * 2 + 1] = cluster_points[(j + ik * n) * 2 + 1];//y
            if (cluster_points[(j + ik * n) * 2]  > RB_ClusterCorners[ik * 2]) 
            RB_ClusterCorners[ik * 2] = cluster_points[(j + ik * n) * 2] ;//x
            if (cluster_points[(j + ik * n) * 2 + 1] > RB_ClusterCorners[ik * 2 + 1]) 
            RB_ClusterCorners[ik * 2 + 1] = cluster_points[(j + ik * n) * 2 + 1] ;//y
        }
        
    }
    for(int ik = 0; ik < k; ik++){//проход по кластерам
        if((LT_ClusterCorners[2 * ik] == 640) ){
        }
        else{
            out->border[out->border_count].w = abs(LT_ClusterCorners[2 * ik] - RB_ClusterCorners[2 * ik]);
            out->border[out->border_count].h = abs(LT_ClusterCorners[2 * ik + 1] - RB_ClusterCorners[2 * ik + 1]);
            out->border[out->border_count].x = LT_ClusterCorners[2 * ik];
            out->border[out->border_count].y = LT_ClusterCorners[2 * ik + 1];
            out->border[out->border_count].color=0xff00ff00;
            out->border_count++;

        }
    }
    free(cluster_points);
    
}

void drawBordersGrayscale(FrameObjectsData *out_data, char *frame) {
    if (out_data == NULL || frame == NULL || out_data->border == NULL) {
        return;
    }
    int frame_w = 640;
    int frame_h = 480;
    int thickness = 3; // Толщина рамки в пикселях

    for (int b = 0; b < out_data->border_count; b++) {
        border current_border = out_data->border[b];

        int x_start = current_border.x;
        int y_start = current_border.y;
        int w = current_border.w;
        int h = current_border.h;

        // Конечные внешние координаты
        int x_end = x_start + w;
        int y_end = y_start + h;

        // Защита от выхода за границы экрана
        if (x_start < 0) x_start = 0;
        if (y_start < 0) y_start = 0;
        if (x_end >= frame_w) x_end = frame_w - 1;
        if (y_end >= frame_h) y_end = frame_h - 1;

        // Проверка корректности рамки
        if (x_start >= x_end || y_start >= y_end) {
            continue;
        }

        // Корректировка толщины, чтобы она не превышала размеры самой рамки
        int t_x = (thickness > (w / 2)) ? (w / 2) : thickness;
        int t_y = (thickness > (h / 2)) ? (h / 2) : thickness;
        if (t_x < 1) t_x = 1;
        if (t_y < 1) t_y = 1;

        // Отрисовка горизонтальных граней (верхней и нижней) с утолщением внутрь
        for (int t = 0; t < t_y; t++) {
            int top_row_offset = (y_start + t) * frame_w;
            int bottom_row_offset = (y_end - t) * frame_w;
            
            for (int x = x_start; x <= x_end; x++) {
                frame[top_row_offset + x] = (char)255;
                frame[bottom_row_offset + x] = (char)255;
            }
        }

        // Отрисовка вертикальных граней (левой и правой) с утолщением внутрь
        for (int y = y_start; y <= y_end; y++) {
            int row_offset = y * frame_w;
            
            for (int t = 0; t < t_x; t++) {
                frame[row_offset + (x_start + t)] = (char)255;
                frame[row_offset + (x_end - t)] = (char)255;
            }
        }
    }
}



