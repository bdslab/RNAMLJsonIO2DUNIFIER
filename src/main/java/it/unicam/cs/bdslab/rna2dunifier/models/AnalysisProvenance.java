/*
 * Copyright 2026 Leonardo Castignani
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

package it.unicam.cs.bdslab.rna2dunifier.models;

/**
 * Records where a single {@link Interaction} came from: which tool produced it,
 * which version of that tool (if reported), when the unification pipeline processed it,
 * and what kind of annotation it represents.
 *
 * <p>Instances are immutable; a {@link Builder} is provided for construction.
 *
 * @author Leonardo Castignani
 * @see Interaction
 */
public final class AnalysisProvenance {

    private final String toolName;
    private final String toolVersion;
    private final String executionDate;
    private final String annotationType;

    private AnalysisProvenance(Builder builder) {
        this.toolName = builder.toolName;
        this.toolVersion = builder.toolVersion;
        this.executionDate = builder.executionDate;
        this.annotationType = builder.annotationType;
    }

    /**
     * Returns the name of the tool that produced the annotated data (e.g. "X3DNA", "FR3D").
     * Always available: it is known from the {@code ToolType} used to select the parser,
     * regardless of whether the tool itself reports its own name in the output.
     *
     * @return the tool name
     */
    public String getToolName() {
        return toolName;
    }

    /**
     * Returns the version of the tool that produced the annotated data.
     * Among the seven supported tools, only x3dna‑DSSR reports this (its top‑level
     * {@code "program"} JSON field).
     *
     * @return the tool version, or {@code null} if not reported by the source tool
     */
    public String getToolVersion() {
        return toolVersion;
    }

    /**
     * Returns the timestamp at which the unification pipeline processed this data.
     * Always generated at processing time (no tool reports this itself).
     *
     * @return the execution timestamp, as an ISO‑8601 string
     */
    public String getExecutionDate() {
        return executionDate;
    }

    /**
     * Returns the kind of annotation this provenance describes (e.g. "base-pair",
     * "stacking", "base-triple").
     *
     * @return the annotation type
     */
    public String getAnnotationType() {
        return annotationType;
    }

    @Override
    public String toString() {
        return (
            "AnalysisProvenance{toolName=" +
            toolName +
            ", toolVersion=" +
            toolVersion +
            ", executionDate=" +
            executionDate +
            ", annotationType=" +
            annotationType +
            "}"
        );
    }

    /**
     * Builder class for {@link AnalysisProvenance}.
     */
    public static class Builder {

        private String toolName;
        private String toolVersion;
        private String executionDate;
        private String annotationType;

        /**
         * Sets the tool name.
         *
         * @param toolName the name of the source tool
         * @return this builder
         */
        public Builder setToolName(String toolName) {
            this.toolName = toolName;
            return this;
        }

        /**
         * Sets the tool version.
         *
         * @param toolVersion the version of the source tool
         * @return this builder
         */
        public Builder setToolVersion(String toolVersion) {
            this.toolVersion = toolVersion;
            return this;
        }

        /**
         * Sets the execution timestamp.
         *
         * @param executionDate the timestamp of the unification run
         * @return this builder
         */
        public Builder setExecutionDate(String executionDate) {
            this.executionDate = executionDate;
            return this;
        }

        /**
         * Sets the annotation type.
         *
         * @param annotationType the kind of annotation (e.g. "base-pair", "stacking")
         * @return this builder
         */
        public Builder setAnnotationType(String annotationType) {
            this.annotationType = annotationType;
            return this;
        }

        /**
         * Builds the {@link AnalysisProvenance} instance.
         *
         * @return a new immutable {@code AnalysisProvenance}
         */
        public AnalysisProvenance build() {
            return new AnalysisProvenance(this);
        }
    }
}
