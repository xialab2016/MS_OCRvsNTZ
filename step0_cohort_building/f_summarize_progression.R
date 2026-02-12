summarize_progression <- function(data, start_subtype) {
  data %>%
    group_by(PATIENT_NUM) %>%
    # Determine the first subtype for each patient
    mutate(first_subtype = first(subtype)) %>%
    summarize(
      started_with_subtype = first_subtype == start_subtype,
      progressed_to_1 = any(subtype == 1 & month > min(month[subtype == start_subtype])),
      progressed_to_2 = any(subtype == 2 & month > min(month[subtype == start_subtype])),
      progressed_to_3 = any(subtype == 3 & month > min(month[subtype == start_subtype])),
      progressed_to_4 = any(subtype == 4 & month > min(month[subtype == start_subtype])),
      .groups = 'drop'
    ) %>%
    filter(started_with_subtype) %>%
    summarize(
      total_start_with_subtype_and_progressed_to_1 = sum(progressed_to_1),
      total_start_with_subtype_and_progressed_to_2 = sum(progressed_to_2),
      total_start_with_subtype_and_progressed_to_3 = sum(progressed_to_3),
      total_start_with_subtype_and_progressed_to_4 = sum(progressed_to_4)
    )
}