idf_component_register(
    SRCS "app_main.c"
         "../../src/nodss_ul_probe.c"
         "../../src/softsim_gate.c"
         "watcher_trial.c"
         "../../src/novsa_dsp.c"
         "../../src/novsa_sync.c"
         "../../src/novsa_ctrl.c"
         "../../src/novsa_pdsch.c"
         "../../src/novsa_turbo.c"
         "../../src/nodss_nr_vsa.c"
         "../../src/nodss_mbsfn.c"
    INCLUDE_DIRS "." "../../include"
    REQUIRES esp_app_format esp_sdr sdr_os esp_timer esp_hw_support esp_psram nvs_flash log
             app_update esp_partition esp_driver_gpio esp_driver_spi esp_driver_i2c
             esp_driver_sdspi sdmmc fatfs
)
target_compile_definitions(${COMPONENT_LIB} PUBLIC NOVSA_RX_ONLY=1 NODSS_RX_ONLY=1)
target_compile_options(${COMPONENT_LIB} PRIVATE -O2 -Wall -Wextra -Werror)
