#ifndef ASTDYN_CORE_MESSAGES_HPP
#define ASTDYN_CORE_MESSAGES_HPP

#include <array>
#include <string_view>

namespace astdyn::core {

enum class Language { English, Italian };

enum class MessageKey {
    ConvergenceError,
    StepSizeMinimumReached,
    MaxStepsExceeded,
    EnergyDriftDetected,
    IntegrationStarted,
    BackPropagationNotSupported,
    FileOpenError,
    InvalidFormat,
    ValueOutOfRange
};

/// One message in every language.
struct LocalizedMessage {
    MessageKey key;
    std::string_view english;
    std::string_view italian;
};

/// Every message, in the order of MessageKey.
inline constexpr std::array MESSAGES = {
    LocalizedMessage{MessageKey::ConvergenceError,
                     "Convergence error in the implicit system.",
                     "Errore di convergenza nel sistema implicito."},
    LocalizedMessage{MessageKey::StepSizeMinimumReached,
                     "Integration step size fell below minimum.",
                     "Passo di integrazione inferiore al minimo consentito."},
    LocalizedMessage{MessageKey::MaxStepsExceeded,
                     "Maximum number of integration steps reached.",
                     "Raggiunto il numero massimo di passi di integrazione."},
    LocalizedMessage{MessageKey::EnergyDriftDetected,
                     "Significant energy drift detected.",
                     "Rilevata deriva energetica significativa."},
    LocalizedMessage{MessageKey::IntegrationStarted,
                     "Starting orbital propagation.",
                     "Inizio della propagazione orbitale."},
    LocalizedMessage{MessageKey::BackPropagationNotSupported,
                     "Back-propagation not supported by this engine.",
                     "Propagazione all'indietro non supportata da questo "
                     "motore."},
    LocalizedMessage{MessageKey::FileOpenError,
                     "Failed to open the requested file.",
                     "Impossibile aprire il file richiesto."},
    LocalizedMessage{MessageKey::InvalidFormat,
                     "Invalid or corrupted file format.",
                     "Formato del file non valido o corrotto."},
    LocalizedMessage{MessageKey::ValueOutOfRange,
                     "Physical value out of acceptable range.",
                     "Valore fisico fuori dai limiti consentiti."},
};

/**
 * @brief Retrieves a localized message string based on the provided key and
 * language. Follows the "Fit in Your Head" protocol: no hardcoded strings in
 * logic.
 */
[[nodiscard]] constexpr std::string_view get_message(
    const MessageKey key, const Language lang) noexcept {
    for (const LocalizedMessage& message : MESSAGES) {
        if (message.key != key) continue;
        return lang == Language::Italian ? message.italian : message.english;
    }
    return "Unknown Message";
}

}  // namespace astdyn::core

#endif  // ASTDYN_CORE_MESSAGES_HPP
