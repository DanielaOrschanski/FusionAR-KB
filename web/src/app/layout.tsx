import type { Metadata } from "next";
import localFont from "next/font/local";
import "./globals.css";
import { Shell } from "@/components/Shell";

const geistSans = localFont({
  src: "./fonts/GeistVF.woff",
  variable: "--font-geist-sans",
  weight: "100 900",
});

export const metadata: Metadata = {
  title: "FusionAR-KB | Public Fusion Knowledge Base",
  description:
    "Multi-cohort RNA-seq fusion atlas with CIViC clinical evidence, structural annotation, and Fusion Tumor Risk (FTR) stratification.",
};

export default function RootLayout({ children }: { children: React.ReactNode }) {
  return (
    <html lang="en">
      <body className={`${geistSans.variable} antialiased`}>
        <Shell>{children}</Shell>
      </body>
    </html>
  );
}
